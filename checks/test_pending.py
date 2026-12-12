"""M127. Deletion logs, deferred incident rows, and joint repair witnesses."""
from itertools import combinations
from random import Random
from collections import Counter


def trial(seed, limit, stats):
    rng = Random(seed)
    n, inv, q = 6, 4, 21
    edges = [(i, j) for i, j in combinations(range(n), 2) for _ in range(60)]
    actual = set(range(len(edges)))
    virtual = actual.copy()
    rows = [{e for e in actual if i in edges[e]} for i in range(n)]
    assert all(len(r) == 300 for r in rows)
    retired = set()
    sample = set()
    draws = {}
    log = []
    last = [0]*n
    witnesses = []

    def draw(t, items):
        for e in sorted(items):
            i, j = edges[e]
            assert max(last[i], last[j]) == t
            take = rng.randrange(inv) == 0
            draws[e, t] = inv*take-1
            if take:
                sample.add(e)

    def refresh(kind, u):
        log.append((kind, u))
        stats[kind] += 1
        sample.difference_update(rows[u])
        for e in rows[u]-actual:
            virtual.remove(e)
            for x in edges[e]:
                rows[x].remove(e)
        last[u] = len(log)
        draw(last[u], rows[u])

    def err(u):
        return inv*len(rows[u] & sample)-len(rows[u])

    pairs = [(i,j,[e for e in rows[i] & rows[j]]) for i,j in combinations(range(n),2)]

    def audit():
        while True:
            u = max(range(n), key=lambda v: abs(err(v)))
            if abs(err(u)) <= limit:
                break
            witnesses.append((len(log)+1, u, 1 if err(u)>0 else -1, abs(err(u))))
            refresh('repair', u)
            assert len(log) < 10000
        assert actual <= virtual and sample <= virtual
        assert all(len(row-actual) < q for row in rows)
        assert all(not rows[v] for v in retired)
        stats['ghost'] += len((virtual-actual) & sample)
        for k in range(1, n//2+1):
            for X in combinations(range(n), k):
                side = set()
                for u in X:
                    side ^= rows[u]
                true = len(side & actual)
                value = inv * len(side & sample)
                inside = sum(draws.get((e, max(last[i], last[j])), 0)
                             for i, j, ids in pairs if i in X and j in X for e in ids)
                assert value-true == sum(err(u) for u in X)-2*inside+len(side-actual)
                assert abs(value-true) <= k*(3*limit+q)+2*abs(inside)
                stats['cuts'] += 1

    draw(0, virtual)
    audit()
    for t in range(200):
        if t in (50, 130):
            # Retire the vertex with the most exposed samples.
            u = max(set(range(n))-retired, key=lambda v: len(rows[v] & sample))
            retired.add(u)
            actual.difference_update(rows[u])
            refresh('retire', u)
        else:
            e = rng.choice(sorted((sample & actual) or actual))
            actual.remove(e)
            stats['deletes'] += 1
        for v in range(n):
            if len(rows[v]-actual) >= q:
                refresh('flush', v)
        audit()

    # Select each signed draw by the vertex-only script; the deletion log
    # and all graph snapshots except the original edge list are unnecessary.
    seen, joint = set(), 0
    for t, v, sign, z in witnesses:
        subtotal = 0
        for e, pair in enumerate(edges):
            if v not in pair:
                continue
            u = max([0]+[a+1 for a, (_, x) in enumerate(log[:t-1]) if x in pair])
            assert (e, u) not in seen
            if (e, u) in draws:
                seen.add((e, u))
                subtotal += sign*draws[e, u]
        assert subtotal == z > limit
        joint += subtotal
    assert not witnesses or joint > limit*len(witnesses)
    stats['witness_bits'] += len(seen)
    assert q*sum(code == 'flush' for code, _ in log) <= len(edges)-len(actual)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    for limit in (48, 96):
        stats = Counter()
        for seed in range(5):
            trial(seed, limit, stats)
        assert stats['flush'] and stats['ghost']
        if limit == 48:
            assert stats['repair'] and stats['witness_bits']
        print('row limit', limit, sorted(stats.items()))
