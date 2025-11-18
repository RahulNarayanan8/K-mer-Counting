#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>
#include <iostream>
#include <time.h>

#include <cuda.h>
#include <thrust/device_ptr.h>
#include <thrust/remove.h>
#include <thrust/sort.h>
#include <thrust/reduce.h>
#include <thrust/device_vector.h>
#include <thrust/iterator/constant_iterator.h>




//Max value of K is 31 for the time being
__host__ __device__ static const uint64_t EMPTY_KEY = 0xFFFFFFFFFFFFFFFFULL;

#ifndef CHUNK_BASES
#define CHUNK_BASES (4 * 1024 * 1024)
#endif

__global__ void kernel_compute_kmers(const char* d_bases, size_t n_bases, int k, uint64_t *d_out_keys);

//lookup function for nucleotides
__host__ __device__ inline uint8_t base_to_bits(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

//computing reverse compliment
__host__ __device__ inline uint64_t revcomp_kmer(uint64_t kmer, int k) {
    uint64_t rev = 0;
    if (kmer == EMPTY_KEY) return kmer;
    for (int i = 0; i < k; ++i) {
        uint64_t base = kmer & 0x3ULL;
        if (base > 3) {
            return EMPTY_KEY;
        }
        uint64_t comp = 3ULL - base;
        rev = (rev << 2) | comp;
        kmer >>= 2;
    }
    return rev;
}

//canonicalization
__host__ __device__ inline uint64_t canonical_kmer(uint64_t kmer, int k) {
    uint64_t rc = revcomp_kmer(kmer, k);
    return (kmer < rc) ? kmer : rc;
}

//getting kmer binary representation from bases
__host__ __device__ inline uint64_t encode_kmer_from_bases(const char *bases, size_t pos, int k) {
    uint64_t key = 0;
    for (int i = 0; i < k; ++i) {
        uint8_t b = base_to_bits(bases[pos + i]);
        if (b >= 4) return EMPTY_KEY;
        key = (key << 2) | (uint64_t)b;
    }
    return key;
}

//second attempt at a kernel. For a chunk each thread computes a single kmer and then moves on to something else. 
__global__ void kernel_compute_kmers(const char* d_bases, size_t n_bases, int k, uint64_t *d_out_keys){
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    size_t n_positions = (n_bases >= (size_t)k) ? (n_bases - k + 1) : 0;

    if (i >= n_positions) return ;

    d_out_keys[i] = canonical_kmer((encode_kmer_from_bases(d_bases, i, k)),k);
}

//reading in chunk
size_t read_fasta_chunk_strip(FILE *fp, char *out_buf, size_t max_bases, char *carry, int k) {
    if (feof(fp) && (!carry || carry[0] == '\0')) return 0;
    
    size_t written = 0;

    size_t carry_len = 0;
    if (carry && carry[0] != '\0') {
        carry_len = strlen(carry);
        if (carry_len > (size_t)(k - 1)) {
            carry_len = k - 1;
        }
        memcpy(out_buf, carry, carry_len);
        written = carry_len;
    }
    if (feof(fp) && carry_len < (size_t)(k - 1)) return 0;

    char line[8192];
    while (written < max_bases && fgets(line, sizeof(line), fp)) {
        if (line[0] == '>') continue; //skip header or comment lines
        for (char *p = line; *p && written < max_bases; ++p) {
            char c = *p;
            if (c == '\n' || c == '\r' || c == ' ' || c == '\t') continue;
            out_buf[written++] = c;
        }
    }
    out_buf[written] = '\0';
    if (written >= (size_t)(k - 1)) {
        memcpy(carry, out_buf + written - (k - 1), k - 1);
        carry[k - 1] = '\0';
    } else {
        memcpy(carry, out_buf, written);
        carry[written] = '\0';
    }

    if (written < (size_t)k) return 0;

    return written;
}

//for debugging and output at the end
std::string decode_kmer(uint64_t key, int k) {
    std::string s(k, 'N');
    for (int i = k - 1; i >= 0; --i) {
        uint8_t b = key & 0x3ULL;
        char c = (b == 0) ? 'A' : (b == 1) ? 'C' : (b == 2) ? 'G' : 'T';
        s[i] = c;
        key >>= 2;
    }
    return s;
}

//disregard commented main methods above
int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <fasta.fa> <k>\n", argv[0]);
        return 1;
    }

    const char *fasta = argv[1];
    int k = atoi(argv[2]);
    if (k <= 0 || k > 31) {
        fprintf(stderr, "k must be 1..31\n");
        return 1;
    }

    FILE *fp = fopen(fasta, "r");
    if (!fp) { perror("fopen"); return 1; }

    size_t host_buf_size = CHUNK_BASES + (k - 1) + 8; //+8 for padding just in case

    //allocating the input buffesr on the host
    char *h_buf[2];
    cudaHostAlloc((void**)&h_buf[0], host_buf_size, cudaHostAllocDefault);
    cudaHostAlloc((void**)&h_buf[1], host_buf_size, cudaHostAllocDefault);

    char *d_bases[2]; //will contain characters
    uint64_t *d_keys[2]; //will contain numbers (kmers)
    size_t max_positions = CHUNK_BASES;

    for (int i = 0; i < 2; ++i) {
        cudaMalloc((void**)&d_bases[i], host_buf_size);
        cudaMalloc((void**)&d_keys[i], sizeof(uint64_t) * max_positions);
    }

    cudaStream_t streams[2];
    cudaStreamCreate(&streams[0]);
    cudaStreamCreate(&streams[1]);

    size_t max_total_kmers = max_positions * 20; //overestimating
    uint64_t *d_all_keys, *d_all_counts;
    cudaMalloc(&d_all_keys, sizeof(uint64_t) * max_total_kmers);
    cudaMalloc(&d_all_counts, sizeof(uint64_t) * max_total_kmers);
    size_t total_kmers_device = 0;

    char carry[64] = {0};
    int cur = 0, next = 1;
    bool done = false;


    //beginning main functionality
    printf("Clock Starting\n");
    clock_t start = clock();
    size_t iter = 0;

    size_t n_bases_cur = read_fasta_chunk_strip(fp, h_buf[cur], CHUNK_BASES, carry, k);
    if (n_bases_cur == 0) { fclose(fp); printf("Empty input.\n"); return 0; }

    while (!done) {
        size_t n_bases_next = read_fasta_chunk_strip(fp, h_buf[next], CHUNK_BASES, carry, k); //next chunk
        if (n_bases_next == 0) done = true;

        size_t n_positions = (n_bases_cur >= (size_t)k) ? (n_bases_cur - k + 1) : 0;

        if (n_positions > 0) {
            cudaMemcpyAsync(d_bases[cur], h_buf[cur], n_bases_cur, cudaMemcpyHostToDevice, streams[cur]);

            int threads_per_block = 512;
            int num_blocks = (n_positions + threads_per_block - 1) / threads_per_block;
            kernel_compute_kmers<<<num_blocks, threads_per_block, 0, streams[cur]>>>(
                d_bases[cur], n_bases_cur, k, d_keys[cur]
            ); //run kernel to get the kmers

            thrust::device_ptr<uint64_t> d_begin(d_keys[cur]);
            thrust::device_ptr<uint64_t> d_end = d_begin + n_positions;
            auto new_end = thrust::remove(thrust::cuda::par.on(streams[cur]), d_begin, d_end, EMPTY_KEY); //removing invalid kmers here
            size_t n_valid = new_end - d_begin;

            //printf("N valid value: %zu", n_valid);

            if (n_valid > 0) {
                //sort and reduce here
                thrust::sort(thrust::cuda::par.on(streams[cur]), d_begin, d_begin + n_valid);

                thrust::device_vector<uint64_t> d_unique(n_valid);
                thrust::device_vector<uint64_t> d_counts(n_valid);
                auto end_pair = thrust::reduce_by_key(
                    thrust::cuda::par.on(streams[cur]),
                    d_begin, d_begin + n_valid,
                    thrust::make_constant_iterator<uint64_t>(1),
                    d_unique.begin(), d_counts.begin()
                );
                size_t n_unique = end_pair.first - d_unique.begin();

                
                cudaMemcpyAsync(d_all_keys + total_kmers_device, thrust::raw_pointer_cast(d_unique.data()),
                                n_unique * sizeof(uint64_t), cudaMemcpyDeviceToDevice, streams[cur]);
                cudaMemcpyAsync(d_all_counts + total_kmers_device, thrust::raw_pointer_cast(d_counts.data()),
                                n_unique * sizeof(uint64_t), cudaMemcpyDeviceToDevice, streams[cur]);
                //chunked result to global
                total_kmers_device += n_unique;
            }
        }

        std::swap(cur, next); //because there are only two streams we can just swap 0 and 1
        n_bases_cur = n_bases_next;
        iter++;
    }

    cudaDeviceSynchronize();

    thrust::device_ptr<uint64_t> d_all_keys_ptr(d_all_keys);
    thrust::device_ptr<uint64_t> d_all_counts_ptr(d_all_counts);

    thrust::sort_by_key(thrust::cuda::par, d_all_keys_ptr, d_all_keys_ptr + total_kmers_device, d_all_counts_ptr);
    auto end_pair = thrust::reduce_by_key(
        thrust::cuda::par,
        d_all_keys_ptr, d_all_keys_ptr + total_kmers_device,
        d_all_counts_ptr,
        d_all_keys_ptr,
        d_all_counts_ptr
    );
    size_t n_final_unique = end_pair.first - d_all_keys_ptr;

    std::vector<uint64_t> unique_host(n_final_unique);
    std::vector<uint64_t> counts_host(n_final_unique);
    cudaMemcpy(unique_host.data(), thrust::raw_pointer_cast(d_all_keys_ptr), n_final_unique * sizeof(uint64_t), cudaMemcpyDeviceToHost);
    cudaMemcpy(counts_host.data(), thrust::raw_pointer_cast(d_all_counts_ptr), n_final_unique * sizeof(uint64_t), cudaMemcpyDeviceToHost);

    clock_t end = clock();
    printf("TIME ELAPSED: %.10f seconds\n", (double)(end-start)/CLOCKS_PER_SEC);

    //cleaning up, freeing, all that stuff
    fclose(fp);
    for (int i = 0; i < 2; ++i) {
        cudaFree(d_bases[i]);
        cudaFree(d_keys[i]);
        cudaFreeHost(h_buf[i]);
        cudaStreamDestroy(streams[i]);
    }
    cudaFree(d_all_keys);
    cudaFree(d_all_counts);

    //top 10 kmers
    printf("Finished. unique kmers: %zu\n", n_final_unique);
    size_t printed = 0;
    for (size_t i = 0; i < n_final_unique && printed < 10; ++i, printed++) {
        printf("kmer=%s count=%llu\n",
               decode_kmer(unique_host[i], k).c_str(), (unsigned long long)counts_host[i]);
    }

    FILE *outputfp; 
    outputfp = fopen("output.txt", "w"); 
    if (outputfp == NULL){ 
        printf("Error in writing kmers to output file"); 
        return 1; 
    } 
    fputs(fasta, outputfp); 
    fprintf(outputfp, "\n\n"); 
    for (size_t i = 0; i < n_final_unique; ++i){ 
        fprintf(outputfp, "%s",decode_kmer(unique_host[i],k).c_str()); 
        fprintf(outputfp, "\t %llu\n", (unsigned long long)counts_host[i]); 
    } 
    fclose(outputfp);
    
    
    return 0;
}