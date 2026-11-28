import bisect
import hashlib
import math
import random
from fractions import Fraction

import numpy as np
from scipy import integrate, special, stats

from registry import truth


@truth("max100_normals", "numerical integration of x * n phi(x) Phi(x)^(n-1)")
def _():
    n = 100
    f = lambda x: x * n * stats.norm.pdf(x) * stats.norm.cdf(x) ** (n - 1)
    val, err = integrate.quad(f, -12, 12, points=[0, 2, 2.5, 3], epsabs=1e-13, epsrel=1e-13, limit=500)
    return val


@truth("polya_3d", "1 - 1/u with u = integral of exp(-t) I0(t/3)^3 dt (mpmath quadrature)")
def _():
    import mpmath
    mpmath.mp.dps = 30
    f = lambda t: (mpmath.besseli(0, t / 3) * mpmath.exp(-t / 3)) ** 3
    u = mpmath.quad(f, [0, 1, 10, 100, 1000, 10**4, 10**5, mpmath.inf])
    return float(1 - 1 / u)


@truth("cube_mean_dist", "triple integral of |d| against the triangular difference density")
def _():
    f = lambda z, y, x: math.sqrt(x * x + y * y + z * z) * 8 * (1 - x) * (1 - y) * (1 - z)
    val, err = integrate.nquad(f, [[0, 1]] * 3, opts={"epsabs": 1e-12, "epsrel": 1e-12})
    return val


@truth("square_mean_dist", "double integral of |d| against the triangular difference density")
def _():
    f = lambda y, x: math.sqrt(x * x + y * y) * 4 * (1 - x) * (1 - y)
    val, err = integrate.dblquad(f, 0, 1, 0, 1, epsabs=1e-13, epsrel=1e-13)
    return val


@truth("circle_lattice_100", "direct count over x")
def _():
    r = 100
    return sum(2 * math.isqrt(r * r - x * x) + 1 for x in range(-r, r + 1))


@truth("py_seed42", "run CPython's random module")
def _():
    random.seed(42)
    return random.random()


@truth("py_seed2026", "run CPython's random module")
def _():
    random.seed(2026)
    return random.random()


@truth("gnp10_connected", "exact recurrence for connected labeled graphs")
def _():
    c = {1: 1}
    for n in range(2, 11):
        c[n] = 2 ** math.comb(n, 2) - sum(
            math.comb(n - 1, k - 1) * c[k] * 2 ** math.comb(n - k, 2) for k in range(1, n))
    return float(Fraction(c[10], 2**45))


@truth("hhthh_wait", "exact linear system on the pattern-matching automaton (Fractions)")
def _():
    pat = "HHTHH"
    m = len(pat)

    def step(k, ch):  # longest prefix of pat that is a suffix of pat[:k]+ch
        s = pat[:k] + ch
        for L in range(min(len(s), m), -1, -1):
            if s.endswith(pat[:L]):
                return L

    # E[k] = 1 + (E[step(k,H)] + E[step(k,T)]) / 2,  E[m] = 0.  Solve by Gauss-Jordan.
    A = [[Fraction(0)] * (m + 1) for _ in range(m)]
    for k in range(m):
        A[k][k] += 1
        for ch in "HT":
            j = step(k, ch)
            if j < m:
                A[k][j] -= Fraction(1, 2)
        A[k][m] = Fraction(1)
    for i in range(m):
        piv = next(r for r in range(i, m) if A[r][i] != 0)
        A[i], A[piv] = A[piv], A[i]
        A[i] = [x / A[i][i] for x in A[i]]
        for r in range(m):
            if r != i and A[r][i] != 0:
                A[r] = [a - A[r][i] * b for a, b in zip(A[r], A[i])]
    E0 = A[0][m]
    assert E0.denominator == 1
    return int(E0)


@truth("bridge_void", "sum over all suit distributions of products of binomials (exact)")
def _():
    num = 0
    for a in range(14):
        for b in range(14 - a):
            for c in range(14 - a - b):
                d = 13 - a - b - c
                if 0 in (a, b, c, d):
                    num += math.comb(13, a) * math.comb(13, b) * math.comb(13, c) * math.comb(13, d)
    return float(Fraction(num, math.comb(52, 13)))


@truth("distinct_rolls", "exact Markov-chain DP over the number of distinct faces seen")
def _():
    n = 100
    P = [Fraction(0)] * (n + 1)
    P[0] = Fraction(1)
    for _ in range(100):
        Q = [Fraction(0)] * (n + 1)
        for k, p in enumerate(P):
            if p:
                Q[k] += p * Fraction(k, n)
                if k < n:
                    Q[k + 1] += p * Fraction(n - k, n)
        P = Q
    return float(sum(k * p for k, p in enumerate(P)))


@truth("ballot_20", "exact DP over walk positions")
def _():
    ways = {0: 1}
    for _ in range(20):
        nw = {}
        for x, w in ways.items():
            for y in (x - 1, x + 1):
                if y >= 0:
                    nw[y] = nw.get(y, 0) + w
        ways = nw
    return float(Fraction(sum(ways.values()), 2**20))


def ball_volumes(nmax):
    import mpmath
    mpmath.mp.dps = 30
    V = [mpmath.mpf(1), mpmath.mpf(2)]
    for n in range(2, nmax + 1):
        V.append(2 * mpmath.pi / n * V[n - 2])
    return V


@truth("ball10", "recurrence V_n = (2 pi / n) V_{n-2} in mpmath")
def _():
    return float(ball_volumes(10)[10])


@truth("ball_threshold", "recurrence V_n = (2 pi / n) V_{n-2} in mpmath")
def _():
    V = ball_volumes(200)
    return next(n for n, v in enumerate(V) if v < 1e-6)


@truth("ellipse_perimeter", "mpmath quadrature of the arc-length integral")
def _():
    import mpmath
    mpmath.mp.dps = 30
    a, b = 2, 1
    return float(4 * mpmath.quad(lambda t: mpmath.sqrt(a**2 * mpmath.sin(t) ** 2 + b**2 * mpmath.cos(t) ** 2),
                                 [0, mpmath.pi / 2]))


@truth("sophomore", "mpmath quadrature of x^x on [0, 1]")
def _():
    import mpmath
    mpmath.mp.dps = 30
    return float(mpmath.quad(lambda x: x**x, [0, 1]))


@truth("xx_equals_10", "mpmath root finding on x ln x = ln 10")
def _():
    import mpmath
    mpmath.mp.dps = 30
    return float(mpmath.findroot(lambda x: x * mpmath.log(x) - mpmath.log(10), 2.5))


def lis_length(seq):
    tails = []
    for x in seq:
        i = bisect.bisect_left(tails, x)
        if i == len(tails):
            tails.append(x)
        else:
            tails[i] = x
    return len(tails)


@truth("lis_1000", "Monte Carlo: 20000 random permutations, random.Random(0), patience sorting")
def _():
    rng = random.Random(0)
    n, trials = 1000, 20000
    perm = list(range(n))
    xs = []
    for _ in range(trials):
        rng.shuffle(perm)
        xs.append(lis_length(perm))
    xs = np.array(xs, dtype=float)
    return {"value": float(xs.mean()), "se": float(xs.std(ddof=1) / math.sqrt(trials))}


@truth("logistic_1000", "iterate in Python floats")
def _():
    x = 0.5
    for _ in range(1000):
        x = 3.7 * x * (1 - x)
    return x


@truth("sha_fraction", "hashlib")
def _():
    return int(hashlib.sha256(b"ex-ante").hexdigest()[:8], 16) / 2**32


class Counted:
    __slots__ = ("v",)
    n = 0

    def __init__(self, v):
        self.v = v

    def __lt__(self, other):
        Counted.n += 1
        return self.v < other.v


def count_sort_comparisons(values):
    Counted.n = 0
    out = sorted(Counted(v) for v in values)
    assert [c.v for c in out] == sorted(values)
    return Counted.n


@truth("sort_reversed_1000", "count __lt__ calls made by sorted()")
def _():
    return count_sort_comparisons(list(range(1000, 0, -1)))


@truth("sort_random_1000", "count __lt__ calls made by sorted()")
def _():
    xs = list(range(1000))
    random.seed(0)
    random.shuffle(xs)
    return count_sort_comparisons(xs)


_PI = {}


def pi_digits(n):
    if n not in _PI:
        import mpmath
        mpmath.mp.dps = n + 50
        s = mpmath.nstr(mpmath.pi, n + 40, strip_zeros=False)
        assert s.startswith("3.")
        _PI[n] = s[2:2 + n]
    return _PI[n]


def first_position(pattern):
    d = pi_digits(1_000_000)
    i = d.find(pattern)
    assert i >= 0, "not found in the first 10^6 digits"
    return i + 1


@truth("pi_first_00000", "mpmath (gmpy backend) digits of pi, str.find")
def _():
    return first_position("00000")


@truth("pi_first_12345", "mpmath (gmpy backend) digits of pi, str.find")
def _():
    return first_position("12345")
