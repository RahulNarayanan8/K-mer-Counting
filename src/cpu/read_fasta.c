#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "read_fasta.h"

char* read_fasta(const char* file_path) {
    FILE *fptr = fopen(file_path, "r");
    if (!fptr) {
        perror("Error opening file");
        return NULL;
    }

    char line[8192];

    //start out at 1MB and is resized later if itds necessary
    size_t capacity = 1 << 20;
    size_t length = 0;
    char *seq = malloc(capacity);
    if (!seq) { perror("malloc failed"); fclose(fptr); return NULL; }

    while (fgets(line, sizeof(line), fptr)) {
        //Skip comments/headers in fasta/fa files
        if (line[0] == '>') continue;

        //copy every non-whitespace char to the sequence
        for (char *p = line; *p; p++) {
            if (!isspace((unsigned char)*p)) {
                if (length + 1 >= capacity) {
                    capacity *= 2;//resizing if needed
                    char *tmp = realloc(seq, capacity);
                    if (!tmp) { perror("realloc failed"); free(seq); fclose(fptr); return NULL; }
                    seq = tmp;
                }
                seq[length++] = *p;
            }
        }
    }

    //must properly terminate the string with the \0 character
    seq[length] = '\0';
    fclose(fptr);
    return seq; //caller must free()
}