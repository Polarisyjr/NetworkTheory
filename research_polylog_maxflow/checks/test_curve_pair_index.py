"""Slot pairs, path multiplicities, packed circuits and storage curve."""
from collections import Counter
from itertools import combinations, product
from random import Random

from curve_pair_index import Index, Reverse, report, pack
from curve_row_weight import rows
from test_curve_row_weight import verify


def reference(graph):
    n, d = len(graph[0])//2, len(graph)
    matches = []
    candidates = []
    for x in range(n):
        paths = []
        for word in range(1 << d):
            route = []
            v = x
            for j, layer in enumerate(graph):
                e = 2*v + ((word >> (d-j-1)) & 1)
                route.append(e)
                v = layer[e]
            paths.append((word, route, v))
        for (a, p, v), (b, q, w) in combinations(paths, 2):
            if v != w or p[-1] == q[-1]:
                continue
            matches.append((x, a, b) if p[-1] < q[-1] else (x, b, a))
            if p[0] != q[0] and all(e//2 != f//2 for e, f in zip(p[1:], q[1:])):
                candidates.append((x, tuple(zip(p, q))))
    return sorted(matches), sorted(candidates)


def compare(index, labels, expected):
    found = []
    stats = {}
    bits, candidates = report(index, labels, stats, lambda *args: found.append(args))
    assert bits == rows(index.prefix+[labels])
    assert (sorted(found), sorted(candidates)) == expected
    return stats


def check_indexes():
    rng = Random(165)
    versions = joins = cycles = 0
    for n, d in [(2, 2), (5, 4), (31, 5), (128, 4)]:
        prefix = [[rng.randrange(n) for _ in range(2*n)] for _ in range(d-1)]
        indexes = [Reverse(prefix)] + [Index(prefix, h) for h in range(d)]
        for h, index in enumerate(indexes[1:]):
            assert index.entries == (n << (h+d))
            assert index.links == (n << (d-h))
        for h in range(d+1):
            for k in range(d+1):
                if k == d and h < d:
                    continue
                index = Index(prefix, h, k)
                indexes.append(index)
                assert index.entries == (n << (h+k))
                assert index.links == (n << max(1, d-h))
                assert index.backlinks == (n << max(1, d-k))
        settings = list(product(range(n), repeat=2*n)) if n == 2 else [
            [rng.randrange(n) for _ in range(2*n)] for _ in range(7)]
        if n <= 31:
            settings.append([0]*(2*n))
        for labels in settings:
            expected = reference(prefix+[labels])
            for index in indexes:
                compare(index, labels, expected)
            joins += len(expected[0])
            cycles += len(expected[1])
            versions += 1
    print('versions, matching words, branch pairs', versions, joins, cycles)


def curve():
    rng = Random(631)
    n, d = 256, 5
    prefix = [[rng.randrange(n) for _ in range(2*n)] for _ in range(d-1)]
    settings = [[rng.randrange(n) for _ in range(2*n)] for _ in range(16)]
    ref = [reference(prefix+[labels]) for labels in settings]
    for h,k in [(h,d) for h in range(d)]+[(2,3), (3,4), (4,4), (5,5)]:
        index = Index(prefix, h, k)
        total = Counter()
        for labels, expected in zip(settings, ref):
            total.update(compare(index, labels, expected))
        print('h k entries links lookups matches', h, k, index.entries, index.links+index.backlinks,
              total['lookups'], total['matches'])


def actual():
    rng = Random(1003)
    for n, d in [(128, 3), (1024, 4), (4096, 5)]:
        pairs = [(rng.randrange(n), rng.randrange(n)) for _ in range(n*64)]
        sizes = []
        saved = []
        buckets = [[] for _ in range(n)]
        for x,y in pairs:
            buckets[x].append(y)
        graph = [[v for bucket in buckets for v in bucket[2*j:2*j+2]]
                 for j in range(d)]
        for method in [Reverse(graph[:-1]), Index(graph[:-1], 0), Index(graph[:-1], 2, 1)]:
            bits, records = report(method, graph[-1], {})
            used = set()
            for _, slots in sorted(records):
                edges = {(j, slot) for j, two in enumerate(slots) for slot in two}
                if edges.isdisjoint(used):
                    used.update(edges)
            saved.append((bits, sorted(records), used))
        assert saved[0] == saved[1] == saved[2]
        for h in ([None, 0, 1, d-1] if n < 4096 else [None, 0]):
            stats = {}
            cycles = pack(n, pairs, stats, d, h)
            used = verify(pairs, cycles)
            assert len(used) == stats['selected']*2*d
            assert all(1 <= len(c) <= 2*d for c in cycles)
            sizes.append((stats['candidates'], len(used)))
        assert all(m == sizes[0][0] and e > 0 for m, e in sizes)
        print('n d and (candidates, covered), sorted', n, d, sizes, len(saved[0][2]))
    assert not pack(8, [(0, 0)]*100, {}, d=3)
    assert pack(3, [(0, 1), (1, 1)], {}) == [[(1, 1)]]


def noisy_tables():
    rng = Random(1975)
    trials = need_mean = 0
    for n, d in [(8, 3), (53, 4), (141, 5)]:
        prefix = [[rng.randrange(n) for _ in range(2*n)] for _ in range(d-1)]
        supports = []
        columns = Counter()
        for x in range(n):
            active = [x]
            for layer in prefix:
                active = [layer[2*u+r] for u in active for r in range(2)]
            slots = [2*v+s for v in active for s in range(2)]
            supports.append(set(slots))
            columns.update(slots)
        alpha = max(columns.values())
        for h in range(50):
            def groups():
                if h == 0:
                    return [set(range(2*n))]
                return [set(rng.sample(range(2*n), rng.randint(1, n))) if i%2 else
                        set(rng.choice(supports)) for i in range(10)]

            left, right = groups(), groups()
            true = [set() for _ in range(n)]
            size = volume = 0
            for a, b in product(left, right):
                roots = range(n) if h == 0 else rng.sample(range(n), rng.randrange(5))
                size += len(roots)
                volume += len(a)*len(b)*len(roots)
                for x in roots:
                    true[x].update(product(a & supports[x], b & supports[x]))

            def residual(rows):
                return sum(max(0, n*len(row & support)-alpha*len(row))**2
                           for row in rows for support in supports)

            hits = sum(map(len, true))
            rhs = (4**d)*size*residual(left)*residual(right)
            assert n*max(0, n*hits-2*alpha*volume)**3 <= rhs
            need_mean += (n**4)*(hits**3) > rhs
            trials += 1
    assert need_mean
    print('overlapping noisy tables, failed without mean in cubic check', trials, need_mean)


if __name__ == '__main__':
    noisy_tables()
    check_indexes()
    curve()
    actual()
