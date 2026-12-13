import random, sys, math
from collections import Counter
from fractions import Fraction as F
from indep import *

rng = random.Random(20261213)
def rand_graph(n, extra, capexp, rng):
    E = [(rng.randrange(i), i, 1 << rng.randrange(capexp + 1)) for i in range(1, n)]
    for _ in range(extra):
        a, b = rng.sample(range(n), 2); E.append((a, b, 1 << rng.randrange(capexp + 1)))
    return E
def grid(a, b, cap=lambda: 1):
    E = []
    for i in range(a):
        for j in range(b):
            v = i * b + j
            if j + 1 < b: E.append((v, v + 1, cap()))
            if i + 1 < a: E.append((v, v + b, cap()))
    return a * b, E
def families():
    yield 'path', 30, [(i, i + 1, 1) for i in range(29)]
    yield 'cycle', 30, [(i, (i + 1) % 30, 1) for i in range(30)]
    yield 'K8', 8, [(i, j, 1) for i in range(8) for j in range(i)]
    yield 'K12par', 12, [(i, j, 1) for i in range(12) for j in range(i)] * 2
    n, E = grid(6, 6); yield 'grid6', n, E
    n, E = grid(5, 8, lambda: 1 << rng.randrange(20)); yield 'grid5x8cap', n, E
    yield 'star', 25, [(0, i, 1) for i in range(1, 25)]
    yield 'star+ring', 25, [(0, i, 1) for i in range(1, 25)] + [(i, i + 1, 1 << 30) for i in range(1, 24)]
    yield 'longbridge', 4, [(0, 1, 1), (0, 2, 1), (1, 2, 2 ** 30), (0, 3, 1)]
    yield 'barbell', 16, [(i, j, 1 << 10) for i in range(8) for j in range(i)] + [(8 + i, 8 + j, 1 << 10) for i in range(8) for j in range(i)] + [(0, 8, 1)]
    # path + matching (the "counterexample N" type)
    r = 8; n = 4 * r
    yield 'path+matching', n, [(i, i + 1, 2) for i in range(n - 1)] + [(i, i + 2 * r, 1) for i in range(2 * r)]
    for t in range(60):
        n = rng.randrange(2, 28)
        yield 'rand', n, rand_graph(n, rng.randrange(0, 3 * n), rng.choice([0, 1, 5, 30]), rng)

stats = Counter(); stats['cone_t_over_alphaR'] = F(0)
ntree = 0
worst = {True: 0.0, False: 0.0}
for name, n, E in families():
    p = len(E)
    for ranked in (True, False):
        for wk in range(6):
            if wk == 0: w = [1] * p
            elif wk == 1: w = [rng.randrange(1, 10 ** 6) for _ in E]
            elif wk == 2: w = [1] * p; w[rng.randrange(p)] = 10 ** 9
            elif wk == 3: w = [2 ** rng.randrange(40) for _ in E]
            else: w = [rng.randrange(1, 4) for _ in E]
            Tr, (D, b, H, P) = tree(n, E, w, ranked, stats)
            u = fund_cuts(n, E, Tr); W = sum(w)
            row = sum(F((p * w[e] + W) * u[e], E[e][2]) for e in Tr) / (p * W)
            assert row <= P
            worst[ranked] = max(worst[ranked], float(row) )
            ntree += 1
print('single trees', ntree, 'max empirical row coefficient ranked/old', worst, 'stats', dict(stats))
print('max cone stop radius as a fraction of R/(4D):', float(stats['cone_t_over_alphaR']))
