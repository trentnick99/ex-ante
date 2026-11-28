/* Collatz statistics. Prints: max_steps argmax (over 1 <= n < LIMIT_MAX)
   and the mean steps over 1 <= n <= LIMIT_MEAN. Steps are applications of
   n -> n/2 (even) or n -> 3n+1 (odd) until reaching 1.
   Usage: collatz LIMIT_MAX LIMIT_MEAN */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc, char **argv) {
    uint64_t L = strtoull(argv[1], 0, 10), M = strtoull(argv[2], 0, 10);
    uint64_t top = L > M + 1 ? L : M + 1;
    uint16_t *steps = calloc(top, sizeof(uint16_t));
    uint32_t best = 0; uint64_t arg = 1; long double sum = 0; uint64_t isum = 0;
    for (uint64_t n = 1; n < top; n++) {
        uint64_t x = n; uint32_t s = 0;
        while (x != 1 && (x >= n || x >= top)) {   /* go until below n (cached) */
            if (x & 1) { if (x > (UINT64_MAX - 1) / 3) { fprintf(stderr, "overflow\n"); return 1; } x = 3 * x + 1; }
            else x >>= 1;
            s++;
        }
        if (x != 1) s += steps[x];
        steps[n] = (uint16_t)s;
        if (n < L && s > best) { best = s; arg = n; }
        if (n <= M) isum += s;
    }
    printf("%u %llu %.10f\n", best, (unsigned long long)arg, (double)isum / (double)M);
    return 0;
}
