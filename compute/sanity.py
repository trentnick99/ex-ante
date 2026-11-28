"""Small-case checks of the ground-truth machinery against textbook values.

These exercise the same code paths as the real computations on inputs whose
answers are standard (and are not among the questions).
"""
import itertools
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np  # noqa: E402

from registry import run_c  # noqa: E402
import numtheory as nt  # noqa: E402
import combinatorics as co  # noqa: E402
import games as ga  # noqa: E402
import analysis as an  # noqa: E402


def check(name, got, want):
    ok = got == want if not isinstance(want, float) else abs(got - want) < 1e-9
    print(f"{'ok ' if ok else 'BAD'} {name}: {got} (expected {want})")
    return ok


results = []
# prime counting and sieves
results.append(check("pi(10^6) via C", int(run_c("primecount", 0, 10**6)[0]), 78498))
results.append(check("pi(10^6) via numpy", int(nt.sieve(10**6).sum()), 78498))
results.append(check("primes in [10^9, 10^9+100)", int(run_c("primecount", 10**9, 10**9 + 100)[0]),
                     sum(nt.is_prime_mr(n) for n in range(10**9, 10**9 + 100))))
results.append(check("factor 2^32+1", nt.factorize(2**32 + 1), [641, 6700417]))
# walks, tours, collatz
results.append(check("SAW(6)", int(run_c("saw", 6)[0]), 780))
results.append(check("knight tours 4x4", int(run_c("knight", 4)[0]), 0))
results.append(check("collatz max < 30", run_c("collatz", 30, 10)[:2], ["111", "27"]))
# combinatorics machinery on small sizes
results.append(check("spanning trees K4", co.spanning_trees(4, list(itertools.combinations(range(4), 2))), 16))
results.append(check("spanning trees Q3", co.spanning_trees(8, co.hypercube_edges(3)), 384))
results.append(check("necklaces n=4 k=2", co._canon_codes(4, 2, False), 6))
results.append(check("bracelets n=6 k=2", co._canon_codes(6, 2, True), 13))
results.append(check("tree canon distinguishes paths/stars",
                     co._tree_canon([[1], [0, 2], [1, 3], [2]]) != co._tree_canon([[1, 2, 3], [0], [0], [0]]), True))
# domino DP on 2x3 and 4x4 by temporarily shrinking via a local copy

def domino(R, C):
    dp = {0: 1}
    for c in range(C):
        for r in range(R):
            nd, bit = {}, 1 << r
            for mask, ways in dp.items():
                if mask & bit:
                    nd[mask & ~bit] = nd.get(mask & ~bit, 0) + ways
                    continue
                if c + 1 < C:
                    nd[mask | bit] = nd.get(mask | bit, 0) + ways
                if r + 1 < R and not mask & (bit << 1):
                    nd[mask | (bit << 1)] = nd.get(mask | (bit << 1), 0) + ways
            dp = nd
    return dp.get(0, 0)

results.append(check("domino 2x3", domino(2, 3), 3))
results.append(check("domino 4x4", domino(4, 4), 36))
results.append(check("8-queens", co.queens(8), 92))
results.append(check("free trees n=10", co.free_trees(10), 106))
results.append(check("unlabeled graphs n=4", co.unlabeled_graphs(4), 11))
results.append(check("unlabeled graphs n=5", co.unlabeled_graphs(5), 34))
results.append(check("reduced latin squares n=4", co.reduced_latin(4), 4))
results.append(check("Hamiltonian cycles Q3", co.cube_hamcycles(3), 6))
results.append(check("NPN classes n=2", co.npn_classes(2), 4))
results.append(check("NPN classes n=3", co.npn_classes(3), 14))
# games
results.append(check("life blinker period", len(ga.life([(0, 0), (1, 0), (2, 0)], 7)), 3))
results.append(check("life glider survives", len(ga.life([(1, 0), (2, 1), (0, 2), (1, 2), (2, 2)], 100)), 5))
# analysis
results.append(check("LIS of 3,1,2,5,4", an.lis_length([3, 1, 2, 5, 4]), 3))
results.append(check("sort comparisons on sorted list of 10", an.count_sort_comparisons(list(range(10))), 9))
results.append(check("pi digits start", an.pi_digits(1000)[:10], "1415926535"))
results.append(check("unit ball V_3", float(an.ball_volumes(3)[3]), 4 / 3 * math.pi))

print("ALL OK" if all(results) else "SOME CHECKS FAILED")
