/* Count primes p with lo <= p < hi using a segmented sieve of Eratosthenes
   over odd numbers. Usage: primecount LO HI   (HI <= ~2^63) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

int main(int argc, char **argv) {
    if (argc != 3) { fprintf(stderr, "usage: %s LO HI\n", argv[0]); return 1; }
    uint64_t lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10);
    uint64_t r = (uint64_t)sqrtl((long double)hi) + 2;
    while (r * r >= hi && r > 0) r--;          /* r = floor(sqrt(hi-1)) */
    /* base primes up to r */
    char *small = calloc(r + 1, 1);
    uint64_t *bp = malloc(sizeof(uint64_t) * (r + 1)); size_t nb = 0;
    for (uint64_t i = 2; i <= r; i++) if (!small[i]) {
        bp[nb++] = i;
        for (uint64_t j = i * i; j <= r; j += i) small[j] = 1;
    }
    uint64_t count = 0;
    if (lo <= 2 && 2 < hi) count++;
    uint64_t start = lo < 3 ? 3 : (lo | 1);   /* first odd >= max(lo,3) */
    const uint64_t SEG = 1u << 21;            /* odd numbers per segment */
    char *seg = malloc(SEG);
    for (uint64_t s = start; s < hi; s += 2 * SEG) {
        uint64_t e = s + 2 * SEG; if (e > hi) e = hi;
        uint64_t n = (e - s + 1) / 2;         /* odd numbers s, s+2, ..., < e */
        memset(seg, 0, n);
        for (size_t k = 1; k < nb; k++) {     /* skip p = 2 */
            uint64_t p = bp[k];
            if (p * p >= e) break;
            uint64_t m = p * p;
            if (m < s) { m = ((s + p - 1) / p) * p; if (!(m & 1)) m += p; }
            for (uint64_t j = (m - s) / 2; j < n; j += p) seg[j] = 1;
        }
        for (uint64_t j = 0; j < n; j++) {
            uint64_t v = s + 2 * j;
            if (!seg[j] && v >= 3) {
                /* v is prime unless it is 1 */
                count++;
            }
        }
    }
    printf("%llu\n", (unsigned long long)count);
    return 0;
}
