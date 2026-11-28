import itertools
import math
from collections import deque

import numpy as np

from registry import truth

# ─────────────────────────── tic-tac-toe ───────────────────────────

LINES = [(0, 1, 2), (3, 4, 5), (6, 7, 8), (0, 3, 6), (1, 4, 7), (2, 5, 8), (0, 4, 8), (2, 4, 6)]


def ttt_winner(b):
    for a, c, d in LINES:
        if b[a] != "." and b[a] == b[c] == b[d]:
            return b[a]
    return None


@truth("ttt_positions", "DFS over legal play from the empty board, collecting distinct boards")
def _():
    seen = set()
    stack = ["........."]
    while stack:
        b = stack.pop()
        if b in seen:
            continue
        seen.add(b)
        if ttt_winner(b) or "." not in b:
            continue
        player = "X" if b.count("X") == b.count("O") else "O"
        for i, ch in enumerate(b):
            if ch == ".":
                stack.append(b[:i] + player + b[i + 1:])
    return len(seen)


# ─────────────────────────── 8-puzzle ───────────────────────────


def puzzle8_bfs():
    goal = "123456780"
    dist = {goal: 0}
    q = deque([goal])
    nbrs = {i: [j for j in (i - 3, i + 3) if 0 <= j < 9] +
               [j for j in (i - 1, i + 1) if 0 <= j < 9 and j // 3 == i // 3] for i in range(9)}
    while q:
        s = q.popleft()
        z = s.index("0")
        d = dist[s] + 1
        for j in nbrs[z]:
            t = list(s)
            t[z], t[j] = t[j], t[z]
            t = "".join(t)
            if t not in dist:
                dist[t] = d
                q.append(t)
    return dist


@truth("puzzle8_god", "breadth-first search over all 181440 reachable states")
def _():
    dist = puzzle8_bfs()
    assert len(dist) == math.factorial(9) // 2
    return max(dist.values())


@truth("puzzle8_at_max", "breadth-first search over all 181440 reachable states")
def _():
    dist = puzzle8_bfs()
    m = max(dist.values())
    return sum(1 for v in dist.values() if v == m)


# ─────────────────────────── 2x2x2 cube ───────────────────────────
# Corner cubies URF=0 UFL=1 ULB=2 UBR=3 DFR=4 DLF=5 DBL=6 DRB=7, moves in the
# "replaced by" convention: (a*b).cp[i] = a.cp[b.cp[i]],
# (a*b).co[i] = a.co[b.cp[i]] + b.co[i] (mod 3). U, R, F never move DBL, so
# the group they generate is the whole 2x2x2 cube group with DBL fixed.

MOVES = {
    "U": ([3, 0, 1, 2, 4, 5, 6, 7], [0, 0, 0, 0, 0, 0, 0, 0]),
    "R": ([4, 1, 2, 0, 7, 5, 6, 3], [2, 0, 0, 1, 1, 0, 0, 2]),
    "F": ([1, 5, 2, 3, 0, 4, 6, 7], [1, 2, 0, 0, 2, 1, 0, 0]),
}


def apply(state, move):
    cp, co = state
    mcp, mco = move
    return tuple(cp[mcp[i]] for i in range(8)), tuple((co[mcp[i]] + mco[i]) % 3 for i in range(8))


def perm_rank(p):
    r, items = 0, sorted(p)
    for i, x in enumerate(p):
        k = items.index(x)
        r += k * math.factorial(len(p) - 1 - i)
        items.pop(k)
    return r


@truth("cube2_qtm", "vectorized BFS over (permutation, orientation) move tables; checks 3674160 states")
def _():
    solved = (tuple(range(8)), (0,) * 8)
    # sanity: each face turn has order 4
    for m in MOVES.values():
        s = solved
        for _ in range(4):
            s = apply(s, m)
        assert s == solved
    gens = []
    for m in MOVES.values():
        m2 = apply(((tuple(range(8))), (0,) * 8), m)        # m as a state
        m3 = apply(apply(m2, m), m)                          # m^3 = inverse quarter turn
        gens += [m, (list(m3[0]), list(m3[1]))]
    perms = list(itertools.permutations(range(8)))
    prank = {p: i for i, p in enumerate(perms)}
    oris = list(itertools.product(range(3), repeat=8))
    orank = {o: i for i, o in enumerate(oris)}
    PT = np.zeros((len(perms), len(gens)), dtype=np.int64)
    OT = np.zeros((len(oris), len(gens)), dtype=np.int64)
    zero_o, ident_p = (0,) * 8, tuple(range(8))
    for i, p in enumerate(perms):
        for g, m in enumerate(gens):
            PT[i, g] = prank[apply((p, zero_o), m)[0]]
    for i, o in enumerate(oris):
        for g, m in enumerate(gens):
            OT[i, g] = orank[apply((ident_p, o), m)[1]]
    NO = len(oris)
    dist = np.full(len(perms) * NO, -1, dtype=np.int8)
    start = prank[ident_p] * NO + orank[zero_o]
    dist[start] = 0
    frontier = np.array([start], dtype=np.int64)
    depth, reached = 0, 1
    while frontier.size:
        p, o = frontier // NO, frontier % NO
        nxt = np.unique(np.concatenate([PT[p, g] * NO + OT[o, g] for g in range(len(gens))]))
        nxt = nxt[dist[nxt] == -1]
        if nxt.size == 0:
            break
        depth += 1
        dist[nxt] = depth
        reached += nxt.size
        frontier = nxt
    assert reached == 3674160, reached
    return depth


# ─────────────────────────── Tower of Hanoi ───────────────────────────


@truth("hanoi4_10", "breadth-first search over all 4^10 states")
def _():
    n, pegs = 10, 4
    start, goal = 0, sum(3 * 4**d for d in range(n))   # all disks on peg 0 / peg 3
    dist = np.full(4**n, -1, dtype=np.int16)
    dist[start] = 0
    q = deque([start])
    pw = [4**d for d in range(n)]
    while q:
        s = q.popleft()
        if s == goal:
            return int(dist[s])
        top = [None] * pegs
        for d in range(n - 1, -1, -1):          # smallest disk wins: scan large -> small
            top[(s // pw[d]) % 4] = d
        for a in range(pegs):
            if top[a] is None:
                continue
            d = top[a]
            for b in range(pegs):
                if b != a and (top[b] is None or top[b] > d):
                    t = s + (b - a) * pw[d]
                    if dist[t] == -1:
                        dist[t] = dist[s] + 1
                        q.append(t)


# ─────────────────────────── Game of Life ───────────────────────────


def life(cells, gens):
    live = set(cells)
    for _ in range(gens):
        counts = {}
        for (x, y) in live:
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    if dx or dy:
                        k = (x + dx, y + dy)
                        counts[k] = counts.get(k, 0) + 1
        live = {c for c, k in counts.items() if k == 3 or (k == 2 and c in live)}
    return live


R_PENTOMINO = [(1, 0), (2, 0), (0, 1), (1, 1), (1, 2)]   # .## / ##. / .#.


@truth("rpent_1000", "set-based Life simulation on an unbounded plane")
def _():
    return len(life(R_PENTOMINO, 1000))


@truth("rpent_2000", "set-based Life simulation on an unbounded plane")
def _():
    return len(life(R_PENTOMINO, 2000))
