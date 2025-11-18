WHERE THINGS ARE:

Code can be found in the `src` directory. GPU and CPU code can be found in the `gpu` and `cpu` subdirectories respectively.

Data can be found in the `data` directory. Files are labeled based on the number of bases contained in the file. 


HOW TO RUN:

Sequential:

Compilation:
gcc count_kmers.c read_fasta.c -o cpukmer

Execution:
./cpukmer ../../data/600k_bases.fa 17

Parallelized:

Compilation:
nvcc count_kmers_gpu.cu -o gpukmer -lm

Execution:
./gpukmer ../../data/600k_bases.fa 17


OTHER DETAILS:
The GPU code does not support values of k greater than 31. This could be a possible future direction for this project.
In the GPU code, counts of kmers are outputted to `output.txt`. 
