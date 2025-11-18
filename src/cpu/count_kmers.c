#include "read_fasta.h"
#include <string.h>
#include <stdint.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include <stdio.h>


#define EMPTY_KEY 0xFFFFFFFFFFFFFFFFULL

//structs for hash table
typedef struct {
    uint64_t key;
    uint32_t count;
} Entry;

typedef struct {
    Entry *table;
    size_t capacity;
    size_t size;
} HashTable;

//create hash table
HashTable* ht_create(size_t capacity) {
    HashTable *ht = malloc(sizeof(HashTable));
    ht->table = malloc(sizeof(Entry) * capacity);
    ht->capacity = capacity;
    ht->size = 0;

    for (size_t i = 0; i < capacity; i++) {
        ht->table[i].key = EMPTY_KEY;
        ht->table[i].count = 0;
    }
    return ht;
}

//hashing function i found on a stack overflow post:
//https://stackoverflow.com/questions/8509180/hashing-a-small-number-to-a-random-looking-64-bit-integer
static inline uint64_t hash_uint64(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

//hash table insert
void ht_insert(HashTable *ht, uint64_t key) {
    uint64_t h = hash_uint64(key);
    size_t idx = h % ht->capacity;
    size_t start = idx;

    while (1) {
        uint64_t current = ht->table[idx].key;

        if (current == EMPTY_KEY) {
            ht->table[idx].key = key;
            ht->table[idx].count = 1;
            ht->size++;
            return;
        } 
        else if (current == key) {
            ht->table[idx].count++;
            return;
        }

        // Collision → probe next
        idx = (idx + 1) % ht->capacity;
        if (idx == start) {
            fprintf(stderr, "ERROR: hash table full!\n");
            exit(EXIT_FAILURE);
        }
    }
}


//hash table lookup
uint32_t ht_get(HashTable *ht, uint64_t key) {
    uint64_t h = hash_uint64(key);
    size_t idx = h % ht->capacity;

    while (1) {
        uint64_t current = ht->table[idx].key;

        if (current == EMPTY_KEY) return 0;
        if (current == key) return ht->table[idx].count;

        idx = (idx + 1) % ht->capacity;
    }
}

//compute reverse compliment of kmer
static inline uint64_t revcomp_kmer(uint64_t kmer, int k) {
    uint64_t rev = 0;
    if (kmer == EMPTY_KEY) return kmer;
    for (int i = 0; i < k; i++) {
        uint64_t base = kmer & 0x3ULL;
        uint64_t comp = 3ULL - base;
        rev = (rev << 2) | comp;
        kmer >>= 2;
    }
    return rev;
}

//canonicalizatoin
static inline uint64_t canonical_kmer(uint64_t kmer, int k) {
    uint64_t rev = revcomp_kmer(kmer, k);
    return (kmer < rev) ? kmer : rev;
}

//old func. pls disregard
uint64_t encode_kmer(const char *seq, int k) {
    uint64_t key = 0;
    for (int i = 0; i < k; i++) {
        uint64_t bits;
        switch (seq[i]) {
            case 'A':  case 'a': bits = 0; break;
            case 'C':  case 'c':bits = 1; break;
            case 'G':  case 'g':bits = 2; break;
            case 'T':  case 't':bits = 3; break;
            //default: bits = 0;  break; // ignore Ns as A
            default: return EMPTY_KEY;
        }
        key = (key << 2) | bits;
    }
    return key;
}

//lookup table for nucleotides
uint8_t BASE_MAP[256] = {
    ['A'] = 0, ['a'] = 0,
    ['C'] = 1, ['c'] = 1,
    ['G'] = 2, ['g'] = 2,
    ['T'] = 3, ['t'] = 3,
    //['N'] = 0, ['n'] = 0
    ['N'] = 4, ['n'] = 4
};

//mapping characters to numbers for more compact representation
static inline uint8_t base_to_bits(char base) {
    return BASE_MAP[(unsigned char)base];
}

// void count_kmers(HashTable *ht, const char *seq, int k) {
//     size_t len = strlen(seq);
//     if (len < k) return;

//     uint64_t key = encode_kmer(seq, k);
//     ht_insert(ht, canonical_kmer(key, k));
//     //ht_insert(ht, key);

//     uint64_t mask = ((1ULL << (2*k)) - 1);

//     for (size_t i = k; i < len; i++) {
//         key = ((key << 2) | base_to_bits(seq[i])) & mask;
//         //ht_insert(ht, key);
//         ht_insert(ht, canonical_kmer(key, k));
//     }
// }

void count_kmers(HashTable *ht, const char *seq, int k) {
    size_t len = strlen(seq);
    if (len < (size_t)k) return;

    uint64_t mask = ((1ULL << (2 * k)) - 1);
    uint64_t key = EMPTY_KEY;
    size_t valid_bases = 0;

    for (size_t i = 0; i < len; i++) {
        uint8_t bits = base_to_bits(seq[i]);

        if (bits >3) {
            valid_bases = 0;
            key = EMPTY_KEY;
            continue;
        }
        if (key == EMPTY_KEY) {
            key = bits;
            valid_bases = 1;
        } else {
            key = ((key << 2) | bits) & mask;
            valid_bases++;
        }

        if (valid_bases >= (size_t)k) {
            uint64_t can_key = canonical_kmer(key, k);
            ht_insert(ht, can_key);
        }
    }
}



int main(int argc, char *argv[]) {
    char *seq = read_fasta(argv[1]);
    printf("Read %zu bases\n", strlen(seq));
    int k = atoi(argv[2]);
    size_t n_kmers = strlen(seq) - k + 1;
    size_t capacity = n_kmers * 2;


    HashTable* ht = ht_create(capacity);
    clock_t start_time, end_time;
    start_time = clock();

    count_kmers(ht, seq, k);
    end_time = clock();
    free(seq);

    printf("TIME ELAPSED: %.10f seconds \n", (double) (end_time - start_time) / CLOCKS_PER_SEC);

    return 0;
}