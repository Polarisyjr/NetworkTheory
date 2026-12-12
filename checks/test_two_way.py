"""M128. Adaptive saturated-edge attacks and boundary, negative excess, pull bills."""
from itertools import combinations
from random import Random
from collections import Counter
from two_way import TwoWay


def check(P, stats):
    P.audit()
    V = sorted(P.live)
    for r in range(1, len(V)//2+1):
        for X in combinations(V, r):
            w = sum((a in X) != (b in X) for i in P.arcs for a,b in [P.edges[i]])
            assert 2*sum(P.d[x] for x in X) <= (P.b+P.c)*w
            stats['cuts'] += 1


def exercise(seed, stats):
    n = 6
    rng = Random(seed)
    edges = list(combinations(range(n), 2))*4
    # Uniform degree 20, initial expansion >= 3/5. b >= 4/(3/5).
    P = TwoWay([20]*n, edges, 8, 12, height=16)
    check(P, stats)
    while P.arcs:
        if seed%2:
            i = max(sorted(P.arcs), key=lambda i: (abs(P.f[i]), rng.random()))
        else:
            i = rng.choice(sorted(P.arcs))
        P.erase(i)
        check(P, stats)
    stats.update(P.stats)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    stats = Counter()
    for seed in range(12):
        exercise(seed, stats)
    print('short heights', sorted(stats.items()))
    # Keep one center under attack through its first trim. The true
    # theoretical height is used in this case. Expansion >= 5/9.
    stats = Counter()
    edges = list(combinations(range(10), 2))*4
    P = TwoWay([36]*10, edges, 8, 48)
    rng = Random(0)
    while not P.stats['trims']:
        e = max(sorted(P.arcs), key=lambda i: (0 in edges[i], rng.random()))
        P.erase(e)
        check(P, stats)
    stats.update(P.stats)
    print('theoretical height', P.limit, sorted(stats.items()))
    assert stats['boundary']*5 <= 2*stats['deletes']
    # Test the actual code paths, including downward height changes.
    assert all(stats[k] for k in ('pull', 'negative', 'down', 'trims', 'boundary'))
