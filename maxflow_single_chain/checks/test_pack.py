"""M121. Adaptive forest deletions, exact cut codes and small-sample repair."""
from collections import Counter
from random import Random
from pack import Pack, Projection
from test_witness import submasks
from test_blocks import audit


def check(graph, rng, sample, tag, seen, stats):
    k = graph.k
    lab = [1 << (sum(x <= i for x in graph.starts)-1) for i in range(graph.n)]
    masks = {e: lab[u] ^ lab[v] for e, (u, v) in graph.edges.items()}
    trees = []
    for j, dc in enumerate(graph.dc):
        audit(dc)
        tree = {e for e in dc.f[0].edges if e >= 0}
        assert tree == {e for e, r in graph.rank.items() if r == j}
        assert {e for e in dc.ends if e >= 0} == {e for e, r in graph.rank.items() if r >= j}
        assert all(-i in dc.f[0].edges for i in range(graph.n) if i not in graph.starts)
        trees.append(tree)
    assert {e for e, z in masks.items() if z} == {e for e, r in graph.rank.items() if r < k}
    qmap = {e: graph.grade(e) for e, z in masks.items() if z}

    def draw(e):
        tag[e] += 1
        q = qmap[e]
        inv = max(1, q // 2)
        sample[e] = (q, inv if rng.randrange(inv) == 0 else 0)

    for e, q in qmap.items():
        if e not in sample or sample[e][0] != q:
            draw(e)
    cuts = []
    codes = {}
    rows = []
    n = len(graph.starts)
    for x in submasks((1 << n)-2):
        cross = {e for e, z in masks.items() if z & x not in (0, z)}
        cuts.append(cross)
        for q in set(qmap.values()):
            if not q:
                continue
            a = frozenset(e for e in cross if qmap[e] == q)
            if not a:
                continue
            j = min(range(q), key=lambda i: len(trees[i] & cross))
            key = q, j, frozenset(trees[j] & cross)
            assert 1 <= len(key[2]) <= len(cross)//q
            assert codes.setdefault(key, a) == a
            stats['codes'] += 1
            if q > 2:
                rows.append((a, len(cross), q))
    for q in set(qmap.values()):
        if q > 2:
            rows.append(({e for e, t in qmap.items() if q == t}, 2*q*n, q))
    for (q, j, code), expected in codes.items():
        if (q, j) in graph.watch:
            assert graph.watch[q, j].report(code) == expected
            stats['listed'] += 1
    for _ in range(5000):
        fail = next(((a, c, q) for a, c, q in rows
                     if 3*abs(sum(sample[e][1]-1 for e in a)) > c), None)
        if not fail:
            break
        a, c, q = fail
        stats['repairs'] += 1
        for e in sorted(a):
            token = e, tag[e]
            assert token not in seen
            seen.add(token)
            draw(e)
    else:
        raise AssertionError("did not stabilize")
    for cross in cuts:
        assert 3*abs(sum(sample[e][1]-1 for e in cross)) <= 2*len(cross)
    stats['cuts'] += len(cuts)


def trial(seed, stats):
    rng = Random(seed)
    n, k = 48, 12
    order = list(range(n))
    rng.shuffle(order)
    edges = {i: tuple(sorted(order[2*i:2*i+2])) for i in range(n//2)}
    graph = Pack(n, edges, range(0, n, k), k)
    graph.watch = {(q, j): Projection(graph, q, j)
                   for q in (1, 2, 4, 8) for j in range(q)} if seed < 3 else {}
    sample, tag, seen = {}, Counter(), set()
    for step in range(15):
        check(graph, rng, sample, tag, seen, stats)
        old = graph.rank.copy()
        ops = graph.ops
        pos = None
        if step % 3 == 0:
            def score(x):
                return sum(sample.get(e, (0, 0))[1] for e, (i, j) in graph.edges.items()
                           if i < x <= j)
            pos = max(set(range(n))-graph.starts, key=score)
            changed = graph.split(pos)
            assert graph.ops - ops <= k*k
        else:
            e = max(graph.edges, key=lambda i: sample.get(i, (0, 0))[1])
            changed = graph.delete(e)
            assert graph.ops - ops <= k
        for watcher in graph.watch.values():
            watcher.sync(changed, pos)
        for e, r in graph.rank.items():
            assert r <= old[e]
        assert changed == {e for e, r in old.items() if graph.rank.get(e) != r}
        stats['changed'] += len(changed)
    check(graph, rng, sample, tag, seen, stats)
    stats['tokens'] += len(seen)
    stats['deletions'] += graph.ops


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    stats = Counter()
    for seed in range(24):
        trial(seed, stats)
    assert stats['repairs'] and stats['listed']
    print('adaptive forest sequences', 24, sorted(stats.items()))
