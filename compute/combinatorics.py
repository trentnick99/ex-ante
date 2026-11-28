import itertools
import math
from fractions import Fraction

import numpy as np

from registry import truth, run_c


def bareiss_det(M):
    """Exact integer determinant (fraction-free Gaussian elimination)."""
    A = [row[:] for row in M]
    n = len(A)
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    A[k], A[i] = A[i], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[-1][-1]


def spanning_trees(n, edges):
    L = [[0] * n for _ in range(n)]
    for u, v in edges:
        L[u][u] += 1
        L[v][v] += 1
        L[u][v] -= 1
        L[v][u] -= 1
    return bareiss_det([row[1:] for row in L[1:]])


def petersen_edges():
    e = []
    for i in range(5):
        e.append((i, (i + 1) % 5))          # outer cycle
        e.append((i, i + 5))                # spokes
        e.append((5 + i, 5 + (i + 2) % 5))  # inner pentagram
    return e


def hypercube_edges(d):
    return [(v, v ^ (1 << b)) for v in range(1 << d) for b in range(d) if v < v ^ (1 << b)]


@truth("partitions_200", "coin-change DP over parts 1..200")
def _():
    N = 200
    p = [1] + [0] * N
    for k in range(1, N + 1):
        for n in range(k, N + 1):
            p[n] += p[n - k]
    return p[N]


@truth("catalan_20", "convolution recurrence C_{n+1} = sum C_i C_{n-i}")
def _():
    C = [1]
    for n in range(20):
        C.append(sum(C[i] * C[n - i] for i in range(n + 1)))
    return C[20]


@truth("bell_15", "Bell triangle (B_0 = 1)")
def _():
    row, bells = [1], [1]
    for _ in range(15):
        new = [row[-1]]
        for x in row:
            new.append(new[-1] + x)
        row = new
        bells.append(row[0])
    return bells[15]


@truth("domino_8x8", "broken-profile dynamic programming (independent of Kasteleyn's formula)")
def _():
    # Cells are processed column by column. Bit r of the mask says whether
    # cell (r, c) is already covered (by a horizontal domino from column c-1
    # or a vertical domino from the cell above). After processing (r, c),
    # bit r describes cell (r, c+1).
    R, C = 8, 8
    dp = {0: 1}
    for c in range(C):
        for r in range(R):
            nd = {}
            bit = 1 << r
            for mask, ways in dp.items():
                if mask & bit:                                  # already covered
                    nd[mask & ~bit] = nd.get(mask & ~bit, 0) + ways
                    continue
                if c + 1 < C:                                   # horizontal domino
                    nd[mask | bit] = nd.get(mask | bit, 0) + ways
                if r + 1 < R and not mask & (bit << 1):         # vertical domino
                    m2 = mask | (bit << 1)
                    nd[m2] = nd.get(m2, 0) + ways
            dp = nd
    return dp.get(0, 0)


@truth("queens_12", "bitmask backtracking")
def _():
    return queens(12)


def queens(n):
    full = (1 << n) - 1

    def solve(cols, d1, d2):
        if cols == full:
            return 1
        cnt = 0
        avail = full & ~(cols | d1 | d2)
        while avail:
            b = avail & -avail
            avail ^= b
            cnt += solve(cols | b, ((d1 | b) << 1) & full, (d2 | b) >> 1)
        return cnt

    return solve(0, 0, 0)


@truth("saw_14", "depth-first enumeration in C (compute/c/saw.c)")
def _():
    return int(run_c("saw", 14)[0])


def _tree_canon(adj):
    n = len(adj)
    # find centers by peeling leaves
    deg = [len(a) for a in adj]
    layer = [v for v in range(n) if deg[v] <= 1]
    removed, remaining = set(), n
    while remaining > 2:
        nxt = []
        for v in layer:
            removed.add(v)
            remaining -= 1
            for w in adj[v]:
                if w not in removed:
                    deg[w] -= 1
                    if deg[w] == 1:
                        nxt.append(w)
        layer = nxt
    centers = [v for v in range(n) if v not in removed]

    def enc(v, parent):
        return "(" + "".join(sorted(enc(w, v) for w in adj[v] if w != parent)) + ")"

    return min(enc(c, -1) for c in centers)


@truth("trees_15", "generate trees by adding leaves, dedupe by center-rooted AHU canonical form")
def _():
    return free_trees(15)


def free_trees(nmax):
    level = {"()": [[]]}  # canonical -> adjacency of a representative
    for n in range(2, nmax + 1):
        nxt = {}
        for adj in level.values():
            for v in range(n - 1):
                new = [a[:] for a in adj] + [[v]]
                new[v].append(n - 1)
                c = _tree_canon(new)
                if c not in nxt:
                    nxt[c] = new
        level = nxt
    return len(level)


def _partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield []
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in _partitions(n - k, k):
            yield [k] + rest


@truth("graphs_9", "Burnside's lemma: for each cycle type build a permutation and count its cycles on vertex pairs")
def _():
    return unlabeled_graphs(9)


def unlabeled_graphs(n):
    total = Fraction(0)
    for lam in _partitions(n):
        perm, start = [0] * n, 0
        for l in lam:
            for i in range(l):
                perm[start + i] = start + (i + 1) % l
            start += l
        seen, cycles = set(), 0
        for e in itertools.combinations(range(n), 2):
            if e in seen:
                continue
            cycles += 1
            x = e
            while x not in seen:
                seen.add(x)
                a, b = perm[x[0]], perm[x[1]]
                x = (a, b) if a < b else (b, a)
        size = math.factorial(n)
        for l, m in ((l, lam.count(l)) for l in set(lam)):
            size //= l**m * math.factorial(m)
        total += Fraction(size * 2**cycles, math.factorial(n))
    assert total.denominator == 1
    return int(total)


@truth("latin_reduced_6", "backtracking with first row and column fixed")
def _():
    return reduced_latin(6)


def reduced_latin(n):
    rows = [set(range(n)) if i == 0 else {i} for i in range(n)]   # values used per row
    cols = [set(range(n)) if j == 0 else {j} for j in range(n)]   # values used per column
    cells = [(i, j) for i in range(1, n) for j in range(1, n)]

    def rec(k):
        if k == len(cells):
            return 1
        i, j = cells[k]
        cnt = 0
        for v in range(n):
            if v not in rows[i] and v not in cols[j]:
                rows[i].add(v)
                cols[j].add(v)
                cnt += rec(k + 1)
                rows[i].discard(v)
                cols[j].discard(v)
        return cnt

    return rec(0)


@truth("petersen_spanning", "matrix-tree theorem, exact Bareiss determinant")
def _():
    return spanning_trees(10, petersen_edges())


@truth("petersen_3col", "brute force over all 3^10 colorings")
def _():
    E = petersen_edges()
    return sum(all(c[u] != c[v] for u, v in E) for c in itertools.product(range(3), repeat=10))


@truth("q4_hamcycles", "DFS for Hamiltonian cycles through vertex 0, halved for direction")
def _():
    return cube_hamcycles(4)


def cube_hamcycles(d):
    N = 1 << d
    adj = [[v ^ (1 << b) for b in range(d)] for v in range(N)]
    count = 0

    def dfs(v, used, depth):
        nonlocal count
        if depth == N:
            if 0 in adj[v]:
                count += 1
            return
        for w in adj[v]:
            if not used >> w & 1:
                dfs(w, used | 1 << w, depth + 1)

    dfs(0, 1, 1)
    assert count % 2 == 0
    return count // 2


@truth("knight_5x5", "exhaustive DFS from all 25 squares in C (compute/c/knight.c)")
def _():
    return int(run_c("knight", 5)[0])


@truth("derangements_12", "recurrence D(n) = (n-1)(D(n-1) + D(n-2))")
def _():
    D = [1, 0]
    for n in range(2, 13):
        D.append((n - 1) * (D[-1] + D[-2]))
    return D[12]


def _canon_codes(n, k, reflect):
    strings = np.array(list(itertools.product(range(k), repeat=n)), dtype=np.int64)
    weights = k ** np.arange(n - 1, -1, -1, dtype=np.int64)
    best = None
    variants = [strings, strings[:, ::-1]] if reflect else [strings]
    for s in variants:
        for r in range(n):
            code = np.roll(s, r, axis=1) @ weights
            best = code if best is None else np.minimum(best, code)
    return np.unique(best).size


@truth("necklaces_12_3", "brute force: canonical rotation of all 3^12 strings")
def _():
    return _canon_codes(12, 3, reflect=False)


@truth("bracelets_12_3", "brute force: canonical rotation/reflection of all 3^12 strings")
def _():
    return _canon_codes(12, 3, reflect=True)


@truth("spanning_q4", "matrix-tree theorem, exact Bareiss determinant")
def _():
    return spanning_trees(16, hypercube_edges(4))


@truth("npn4", "brute force: min truth table over all 768 NPN transforms of all 65536 functions")
def _():
    return npn_classes(4)


def npn_classes(n):
    F = np.arange(1 << (1 << n), dtype=np.int64)
    best = np.full_like(F, 1 << 62)
    for perm in itertools.permutations(range(n)):
        for neg in range(1 << n):
            idx = []
            for i in range(1 << n):
                bits = [(i >> perm[b]) & 1 for b in range(n)]
                j = sum(bit << b for b, bit in enumerate(bits)) ^ neg
                idx.append(j)
            G = np.zeros_like(F)
            for i, j in enumerate(idx):
                G |= ((F >> j) & 1) << i
            best = np.minimum(best, G)
            best = np.minimum(best, G ^ ((1 << (1 << n)) - 1))
    return int(np.unique(best).size)


@truth("lookandsay_40", "iterate the look-and-say rule")
def _():
    s = "1"
    for _ in range(39):
        s = "".join(str(len(list(g))) + d for d, g in itertools.groupby(s))
    return len(s)
