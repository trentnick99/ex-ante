"""Second, independent computations for (a) every item where a prediction
missed and (b) a seeded random sample of 12 items where it hit.

The sample was drawn with random.Random(20261128).sample(sorted(hit_ids), 12)
after scoring, so the effort spent checking does not depend on whether a
prediction was right.

Writes results/crosscheck.json.
"""
import json
import math
import os
import random
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

import numtheory as nt  # noqa: E402
from registry import run_c  # noqa: E402

CHECKS = {}


def second(qid, method, group):
    def wrap(fn):
        CHECKS[qid] = (fn, method, group)
        return fn
    return wrap


# ───────────────────────────── misses ─────────────────────────────

@second("two_squares_1e6", "Fermat's two-squares theorem: every prime 3 mod 4 to an even power (spf factorization)", "miss")
def _():
    N = 10**6
    spf = np.zeros(N + 1, dtype=np.int64)
    for p in nt.primes_upto(N):
        blk = spf[p::p]
        blk[blk == 0] = p
    c = 0
    for n in range(1, N + 1):
        m, ok = n, True
        while m > 1:
            p, e = int(spf[m]), 0
            while m % p == 0:
                m //= p
                e += 1
            if p % 4 == 3 and e % 2:
                ok = False
                break
        c += ok
    return c


@second("lis_1000", "fresh Monte Carlo with a different seed (random.Random(1), 20000 trials); LIS code checked against O(n^2) DP", "miss")
def _():
    from analysis import lis_length
    rng = random.Random(7)
    for _ in range(50):                      # validate patience sorting
        s = [rng.random() for _ in range(60)]
        best = [1] * len(s)
        for i in range(len(s)):
            for j in range(i):
                if s[j] < s[i]:
                    best[i] = max(best[i], best[j] + 1)
        assert max(best) == lis_length(s)
    rng = random.Random(1)
    perm, xs = list(range(1000)), []
    for _ in range(20000):
        rng.shuffle(perm)
        xs.append(lis_length(perm))
    xs = np.array(xs, float)
    return {"value": float(xs.mean()), "se": float(xs.std(ddof=1) / math.sqrt(len(xs)))}


@second("sha_fraction", "hashlib digest bytes via int.from_bytes", "miss")
def _():
    import hashlib
    h = hashlib.sha256()
    h.update("ex-ante".encode("ascii"))
    return int.from_bytes(h.digest()[:4], "big") / 2**32


@second("py_seed2026", "fresh interpreter subprocess", "miss")
def _():
    out = subprocess.run([sys.executable, "-I", "-c", "import random; random.seed(2026); print(repr(random.random()))"],
                         capture_output=True, text=True, check=True)
    return float(out.stdout)


@second("rpent_1000", "numpy array Life (shifted-slice neighbour sums) on a 1600x1600 dead-boundary grid", "miss")
def _():
    n = 1600
    g = np.zeros((n, n), dtype=np.uint8)
    c = n // 2
    for x, y in [(1, 0), (2, 0), (0, 1), (1, 1), (1, 2)]:
        g[c + y, c + x] = 1
    pops = {}
    for gen in range(1, 2001):
        p = np.pad(g, 1)
        nb = (p[:-2, :-2] + p[:-2, 1:-1] + p[:-2, 2:] + p[1:-1, :-2] +
              p[1:-1, 2:] + p[2:, :-2] + p[2:, 1:-1] + p[2:, 2:])
        g = ((nb == 3) | ((g == 1) & (nb == 2))).astype(np.uint8)
        if gen in (1000, 2000):
            pops[gen] = int(g.sum())
    assert g[:5].sum() == g[-5:].sum() == g[:, :5].sum() == g[:, -5:].sum() == 0  # nothing reached the edge
    return {"value": pops[1000], "also_gen_2000": pops[2000]}


@second("odd_digit_primes_1e6", "enumerate all 19530 odd-digit numbers below 10^6, Miller-Rabin each", "miss")
def _():
    import itertools
    c = 0
    for L in range(1, 7):
        for digs in itertools.product("13579", repeat=L):
            c += nt.is_prime_mr(int("".join(digs)))
    return c


@second("smooth_100_1e6", "generate all 100-smooth numbers <= 10^6 by multiplying primes recursively", "miss")
def _():
    primes = [p for p in range(2, 101) if all(p % d for d in range(2, p))]
    N = 10**6
    count = 0

    def rec(i, v):
        nonlocal count
        count += 1
        for j in range(i, len(primes)):
            w = v * primes[j]
            if w > N:
                break
            rec(j, w)

    rec(0, 1)
    return count


@second("triplets_1e6", "Miller-Rabin on p, p+2, p+6 for every p below 10^6", "miss")
def _():
    mr = nt.is_prime_mr
    return sum(1 for p in range(2, 10**6 - 5) if mr(p) and mr(p + 2) and mr(p + 6))


# ───────────────────────── random sample of hits ─────────────────────────

@second("ball_threshold", "closed form pi^(n/2) / Gamma(n/2 + 1) via lgamma", "sample")
def _():
    return next(n for n in range(1, 200) if (n / 2) * math.log(math.pi) - math.lgamma(n / 2 + 1) < math.log(1e-6))


@second("catalan_20", "closed form C(40,20) / 21", "sample")
def _():
    v, r = divmod(math.comb(40, 20), 21)
    assert r == 0
    return v


@second("coprime_1000", "2 * sum of Euler phi(k) for k <= 1000, minus 1 (totient sieve)", "sample")
def _():
    N = 1000
    phi = list(range(N + 1))
    for p in range(2, N + 1):
        if phi[p] == p:
            for m in range(p, N + 1, p):
                phi[m] -= phi[m] // p
    return (2 * sum(phi[1:]) - 1) / N**2


@second("cube_mean_dist", "Robbins' closed form, evaluated in mpmath", "sample")
def _():
    import mpmath
    mpmath.mp.dps = 30
    s2, s3 = mpmath.sqrt(2), mpmath.sqrt(3)
    v = (4 + 17 * s2 - 6 * s3 - 7 * mpmath.pi) / 105 + mpmath.log(1 + s2) / 5 + 2 * mpmath.log(2 + s3) / 5
    return float(v)


@second("latin_reduced_6", "row-by-row backtracking over permutations (different search order)", "sample")
def _():
    import itertools
    n = 6
    perms_by_first = {i: [p for p in itertools.permutations(range(n)) if p[0] == i] for i in range(n)}

    def rec(rows):
        k = len(rows)
        if k == n:
            return 1
        cnt = 0
        for p in perms_by_first[k]:
            if all(p[j] != r[j] for r in rows for j in range(n)):
                cnt += rec(rows + [p])
        return cnt

    return rec([tuple(range(n))])


@second("pi_1e7", "C segmented sieve (compute/c/primecount.c)", "sample")
def _():
    return int(run_c("primecount", 0, 10**7 + 1)[0])


@second("pi_2_32", "Lucy_Hedgehog prime-counting algorithm (no sieve over [0, 2^32))", "sample")
def _():
    x = 2**32
    r = math.isqrt(x)
    V = [x // i for i in range(1, r + 1)]
    V += list(range(V[-1] - 1, 0, -1))
    S = {v: v - 1 for v in V}
    for p in range(2, r + 1):
        if S[p] > S[p - 1]:
            sp, p2 = S[p - 1], p * p
            for v in V:
                if v < p2:
                    break
                S[v] -= S[v // p] - sp
    return S[x - 1] if (x - 1) in S else S[x] - nt.is_prime_mr(x)


@second("polya_3d", "Watson's closed form with Gamma(1/24) Gamma(5/24) Gamma(7/24) Gamma(11/24)", "sample")
def _():
    import mpmath
    mpmath.mp.dps = 30
    g = mpmath.gamma
    u = mpmath.sqrt(6) / (32 * mpmath.pi**3) * g(mpmath.mpf(1) / 24) * g(mpmath.mpf(5) / 24) * g(mpmath.mpf(7) / 24) * g(mpmath.mpf(11) / 24)
    return float(1 - 1 / u)


@second("popcount_3_100", "shift-and-mask loop", "sample")
def _():
    n, c = 3**100, 0
    while n:
        c += n & 1
        n >>= 1
    return c


@second("q4_hamcycles", "Held-Karp subset DP counting Hamiltonian paths from vertex 0", "sample")
def _():
    N = 16
    adj = [[v ^ (1 << b) for b in range(4)] for v in range(N)]
    dp = [[0] * N for _ in range(1 << N)]
    dp[1][0] = 1
    for mask in range(1 << N):
        if not mask & 1:
            continue
        row = dp[mask]
        for v in range(N):
            w = row[v]
            if w:
                for u in adj[v]:
                    if not mask >> u & 1:
                        dp[mask | 1 << u][u] += w
    full = (1 << N) - 1
    total = sum(dp[full][v] for v in adj[0])
    assert total % 2 == 0
    return total // 2


@second("sophomore", "series sum of (-1)^(n+1) n^(-n) (mpmath nsum)", "sample")
def _():
    import mpmath
    mpmath.mp.dps = 30
    return float(mpmath.nsum(lambda n: (-1) ** (n + 1) * n ** (-n), [1, mpmath.inf]))


@second("xx_equals_10", "Lambert W: x = exp(W(ln 10))", "sample")
def _():
    from scipy.special import lambertw
    return float(np.exp(lambertw(math.log(10)).real))


# ─────────────────── extra check, outside the protocol ───────────────────
# mpmath.nzeros(1000) returned suspiciously quickly, so it is checked by an
# unrelated method: sign changes of the Riemann-Siegel Z function on a grid.
# (A sign-change count can only undercount, so agreement is meaningful.)

@second("zeta_zeros_1000", "sign changes of Riemann-Siegel Z(t) on a 0.01 grid over (0, 1000)", "extra")
def _():
    import mpmath
    mpmath.mp.dps = 15
    ts = np.arange(1.0, 1000.0, 0.01)
    signs = np.sign([float(mpmath.siegelz(t)) for t in ts])
    return int(np.sum(signs[1:] != signs[:-1]))


def main(ids):
    ans = json.load(open(os.path.join(ROOT, "results", "answers.json")))["answers"]
    path = os.path.join(ROOT, "results", "crosscheck.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    for qid in ids or CHECKS:
        fn, method, group = CHECKS[qid]
        res = fn()
        entry = res if isinstance(res, dict) else {"value": res}
        first = ans[qid]["value"]
        v = entry["value"]
        if "se" in entry:
            agree = abs(v - first) < 4 * math.hypot(entry["se"], ans[qid]["se"])
        elif isinstance(first, float) or isinstance(v, float):
            agree = abs(v - first) <= 1e-9 * max(1.0, abs(first))
        else:
            agree = v == first
        entry.update(first_value=first, method=method, group=group, agree=bool(agree))
        out[qid] = entry
        print(f"{group:6s} {qid:22s} first={first!r:>22} second={v!r:>22} {'AGREE' if agree else 'DISAGREE'}", flush=True)
        json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
