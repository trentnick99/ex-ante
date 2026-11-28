import math
from functools import lru_cache

import numpy as np

from registry import truth, run_c


@lru_cache(maxsize=None)
def sieve(n):
    """Boolean array is_prime[0..n]."""
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for p in range(2, math.isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = False
    return s


def primes_upto(n):
    return np.flatnonzero(sieve(n))


def is_prime_mr(n):
    """Deterministic Miller-Rabin for n < 3.3e24."""
    if n < 2:
        return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41]
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    if n % 2 == 0:
        return 2
    import random
    rng = random.Random(12345)
    while True:
        y, c, m = rng.randrange(1, n), rng.randrange(1, n), 128
        g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g


def factorize(n):
    if n == 1:
        return []
    if is_prime_mr(n):
        return [n]
    for p in range(2, 1000):
        if n % p == 0:
            return [p] + factorize(n // p)
    d = pollard_brent(n)
    return sorted(factorize(d) + factorize(n // d))


@truth("pi_1e7", "numpy sieve of Eratosthenes")
def _():
    return int(sieve(10**7).sum())


@truth("prime_1e6th", "sieve to 1.6e7, index 999999")
def _():
    return int(primes_upto(16_000_000)[999_999])


@truth("pi_2_32", "segmented odd-only sieve in C (compute/c/primecount.c)")
def _():
    return int(run_c("primecount", 0, 2**32)[0])


@truth("twin_1e6", "sieve; count p with p, p+2 prime and p+2 <= 10^6")
def _():
    s = sieve(10**6)
    p = np.flatnonzero(s[: 10**6 - 1])
    return int(np.sum(s[p + 2]))


@truth("carmichael_1e6", "smallest-prime-factor sieve + Korselt's criterion")
def _():
    N = 10**6
    spf = np.zeros(N, dtype=np.int64)
    for p in range(2, N):
        if spf[p] == 0:
            spf[p::p][spf[p::p] == 0] = p
    count = 0
    for n in range(3, N, 2):
        if spf[n] == n:
            continue
        m, ok, primes = n, True, []
        while m > 1:
            p = int(spf[m])
            m //= p
            if m % p == 0:
                ok = False
                break
            primes.append(p)
        if ok and all((n - 1) % (p - 1) == 0 for p in primes):
            count += 1
    return count


@truth("mertens_1e6", "linear sieve for the Mobius function, then sum")
def _():
    N = 10**6
    mu = np.ones(N + 1, dtype=np.int64)
    mu[0] = 0
    isp = sieve(N)
    for p in np.flatnonzero(isp):
        mu[p::p] *= -1
        if p * p <= N:
            mu[p * p::p * p] = 0
    return int(mu[1:].sum())


@truth("squarefree_1e6", "mark multiples of p^2, count the rest (independent of Mobius)")
def _():
    N = 10**6
    sq = np.zeros(N + 1, dtype=bool)
    for p in primes_upto(1000):
        sq[p * p::p * p] = True
    return int(N - sq[1:].sum())


@truth("digitsum_3_100", "big-integer arithmetic")
def _():
    return sum(map(int, str(3**100)))


@truth("lpf_2_64_plus_1", "Pollard-Brent rho + deterministic Miller-Rabin, product checked")
def _():
    n = 2**64 + 1
    f = factorize(n)
    assert math.prod(f) == n and all(is_prime_mr(x) for x in f)
    return max(f)


@truth("palprimes_7", "generate all 7-digit palindromes, test with sieve to 10^7")
def _():
    s = sieve(10**7)
    c = 0
    for half in range(1000, 10000):
        t = str(half)
        n = int(t + t[-2::-1])
        c += bool(s[n])
    return c


@truth("maxgap_1e6", "max difference of consecutive primes below 10^6")
def _():
    return int(np.diff(primes_upto(10**6 - 1)).max())


@truth("primes_window_1e12", "segmented sieve in C over [10^12, 10^12 + 10^6)")
def _():
    return int(run_c("primecount", 10**12, 10**12 + 10**6)[0])


@truth("two_squares_1e6", "mark every a^2 + b^2 <= 10^6, count marked n >= 1")
def _():
    N = 10**6
    m = np.zeros(N + 1, dtype=bool)
    for a in range(0, 1001):
        b = np.arange(a, math.isqrt(max(N - a * a, 0)) + 1)
        m[a * a + b * b] = True
    return int(m[1:].sum())


@truth("primes_n2p1_1e4", "deterministic Miller-Rabin on n^2+1")
def _():
    return sum(is_prime_mr(n * n + 1) for n in range(1, 10**4 + 1))


@truth("recip_primes_1e6", "exact sieve, math.fsum of 1/p")
def _():
    return math.fsum(1.0 / p for p in primes_upto(10**6).tolist())


@truth("divisor_sum_1e6", "sum of floor(N/k), cross-checked by a divisor-count sieve")
def _():
    N = 10**6
    a = sum(N // k for k in range(1, N + 1))
    d = np.zeros(N + 1, dtype=np.int64)
    for k in range(1, N + 1):
        d[k::k] += 1
    assert int(d[1:].sum()) == a
    return a


@truth("popcount_3_100", "bin(3**100).count('1')")
def _():
    return bin(3**100).count("1")


@truth("odd_digit_primes_1e6", "sieve, filter primes whose digits are all odd")
def _():
    odd = set("13579")
    return sum(1 for p in primes_upto(10**6 - 1).tolist() if set(str(p)) <= odd)


@truth("mult_table_1000", "numpy unique over the 1000x1000 multiplication table")
def _():
    a = np.arange(1, 1001, dtype=np.int64)
    return int(np.unique(np.outer(a, a)).size)


@truth("smooth_100_1e6", "largest-prime-factor sieve, count lpf <= 100 (n=1 included)")
def _():
    N = 10**6
    lpf = np.ones(N + 1, dtype=np.int64)
    for p in primes_upto(N):
        lpf[p::p] = p
    return int(np.sum(lpf[1:] <= 100))


@truth("triplets_1e6", "sieve; p, p+2, p+6 prime with p+6 <= 10^6")
def _():
    s = sieve(10**6)
    p = np.flatnonzero(s[: 10**6 - 5])
    return int(np.sum(s[p + 2] & s[p + 6]))


@truth("chebyshev_bias_1e6", "sieve, primes <= 10^6 by residue mod 4")
def _():
    p = primes_upto(10**6)
    return int(np.sum(p % 4 == 3) - np.sum(p % 4 == 1))


@truth("coprime_1000", "numpy gcd over all 10^6 ordered pairs")
def _():
    a = np.arange(1, 1001)
    return int(np.sum(np.gcd.outer(a, a) == 1)) / 10**6


@truth("perfect_powers_1e6", "set of all a^b <= 10^6")
def _():
    s = set()
    for b in range(2, 21):
        a = 2
        while a**b <= 10**6:
            s.add(a**b)
            a += 1
    return len(s)


@truth("divisors_10fact", "trial division over 1..sqrt(10!)")
def _():
    n = math.factorial(10)
    c = 0
    for d in range(1, math.isqrt(n) + 1):
        if n % d == 0:
            c += 1 if d * d == n else 2
    return c


@truth("min_1000_divisors", "exhaustive search over non-increasing exponent vectors")
def _():
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    best = [None]

    def rec(rem, idx, maxe, val):
        if rem == 1:
            if best[0] is None or val < best[0]:
                best[0] = val
            return
        if idx >= len(primes):
            return
        for e in range(1, maxe + 1):
            if rem % (e + 1) == 0:
                rec(rem // (e + 1), idx + 1, e, val * primes[idx] ** e)

    rec(1000, 0, 999, 1)
    # independent sanity check of the divisor count
    n, c = best[0], 1
    for p in primes:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        c *= e + 1
    assert c == 1000 and n == 1
    return best[0]


@truth("zeros_1000fact", "string of 1000!")
def _():
    s = str(math.factorial(1000))
    return len(s) - len(s.rstrip("0"))


@truth("digits_1000fact", "len(str(1000!))")
def _():
    return len(str(math.factorial(1000)))


@truth("pow17_mod1000", "17**17 % 1000 with big integers")
def _():
    return 17**17 % 1000


@truth("fib10000_digits", "iterate big-integer Fibonacci")
def _():
    a, b = 1, 1  # F1, F2
    for _ in range(10000 - 2):
        a, b = b, a + b
    return len(str(b))


@truth("zeta_zeros_1000", "mpmath.nzeros (Turing's method)")
def _():
    import mpmath
    mpmath.mp.dps = 20
    return int(mpmath.nzeros(1000))


@truth("collatz_max_1e7", "memoized brute force in C (compute/c/collatz.c)")
def _():
    return int(run_c("collatz", 10**7, 10**6)[0])


@truth("collatz_mean_1e6", "memoized brute force in C (compute/c/collatz.c)")
def _():
    return float(run_c("collatz", 10**7, 10**6)[2])


@truth("two_cubes_1e6", "set of a^3 + b^3 <= 10^6 with 1 <= a <= b")
def _():
    s = set()
    for a in range(1, 101):
        for b in range(a, 101):
            v = a**3 + b**3
            if v <= 10**6:
                s.add(v)
    return len(s)
