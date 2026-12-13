import random, sys, math
from collections import Counter
from fractions import Fraction as F
from indep import *
from run1 import rand_graph, grid
rng = random.Random(7)
def gs():
    yield 'longbridge', 4, [(0, 1, 1), (0, 2, 1), (1, 2, 2 ** 30), (0, 3, 1)]
    yield 'K7', 7, [(i, j, 1) for i in range(7) for j in range(i)]
    n, E = grid(4, 4); yield 'grid4', n, E
    r = 4; n = 4 * r
    yield 'path+matching', n, [(i, i + 1, 2) for i in range(n - 1)] + [(i, i + 2 * r, 1) for i in range(2 * r)]
    yield 'star+ring', 12, [(0, i, 1) for i in range(1, 12)] + [(i, i + 1, 1 << 20) for i in range(1, 11)]
    for t in range(14):
        n = rng.randrange(3, 14)
        yield 'rand', n, rand_graph(n, rng.randrange(1, 2 * n), rng.choice([0, 3, 20]), rng)
stats = Counter()
for name, n, E in gs():
    p = len(E)
    xs = [[rng.random() for _ in range(n)] for _ in range(2)] + [[1 if v < n // 2 else 0 for v in range(n)], [1 if v == 0 else 0 for v in range(n)]]
    xs = [[F(v).limit_denominator(1000) for v in x] for x in xs]
    for j in sorted({1, max(1, p // 4), p - 1}):
        if j >= p: continue
        # (i) proven coefficient
        r1 = family(n, E, j, True, stats, None, rng, xs)
        # (ii) small claimed coefficient A: smallest power of two for which the row bound held in all rounds
        A = 2
        while True:
            r2 = family(n, E, j, True, stats, A, rng, xs)
            if r2[0] == 'ok': break
            A *= 2
        print(name, 'n', n, 'p', p, 'j', j, 'proved:', r1[1:], ' small A=%d:' % A, r2[1:])
print({k: (float(v) if isinstance(v, F) else v) for k, v in stats.items()})
