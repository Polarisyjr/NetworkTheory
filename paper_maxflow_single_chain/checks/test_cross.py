"""M133. Compare HLD buckets with all fixed-tree cuts after each edit batch."""
from collections import Counter
from random import Random
from chain_snapshot import Snapshot, width
from cross import Cross
from local_rooted import LocalRooted
from tour import Tour


def run(seed, stats):
    rng = Random(seed)
    n, limit = 32, 2+seed%7
    V = set(range(n))
    y, g = [0]*n, [0]*n
    edges = {v: (v, rng.randrange(v), 1 << rng.randrange(6)) for v in range(1, n)}
    for e in range(n, 3*n):
        a, b = rng.sample(range(n), 2)
        edges[e] = a, b, 1 << rng.randrange(6)
    # Fixed reference tree. Deliberately unrelated to changing forest layers.
    par = [0]+[rng.randrange(v) for v in range(1, n)]
    idx = Cross(par, limit)
    cuts = [{v} for v in range(n)]
    for v in reversed(range(1, n)):
        cuts[par[v]] |= cuts[v]
    for a, b, w in edges.values():
        idx.path(a, b, price=w)
    layers, req, old = [], set(), set()
    for step in range(48):
        points, Q, real = V, edges, edges
        aux = set()
        depth = rng.choice((0, 1, 2, 3, 3, 3)) if step else 0
        for i in range(3):
            if i >= depth:
                tree = [(v, rng.randrange(v)) for v in range(1, len(points))]
                layer = Snapshot(points, Q, y, rng, stats, tree, LocalRooted)
                for v in range(1, len(points)):
                    if rng.randrange(3) == 0:
                        layer.f.mark(v)
                layer.sync(points, Q, set(), initial=True)
                layers[i:] = [layer]
            else:
                layer = layers[i]
                req = layer.sync(points, Q, req)
            real = layer.verify(real)
            for v in layer.sides:
                a, b = layer.V[v], layer.V[layer.f.par[v]]
                if i < depth:
                    assert (a, b, i) not in hit
                aux.add((a, b, i))
            points, Q = layer.roots, layer.out
        aux.update((v, 0, 3) for v in points-{0})
        assert len(aux) == n-1
        for move, diff in ((-1, old-aux), (1, aux-old)):
            for e in diff:
                idx.path(*e[:2], count=move, edge=e)
        old = aux
        for _ in range(3):
            a, b = rng.sample(range(n), 2)
            g[a] += 25
            g[b] -= 25
            idx.path(a, 0, score=25)
            idx.path(b, 0, score=-25)
        best = idx.best()
        want = []
        for v in range(1, n):
            X = cuts[v]
            count = sum((a in X) != (b in X) for a, b, _ in aux)
            if count <= limit:
                for s in (-1, 1):
                    want.append((s*sum(g[a] for a in X)-width(edges, X), v, s))
        req, hit = set(), set()
        if not want:
            assert best is None
            continue
        assert best[:3] == max(want)
        score, v, s, hit = best
        X = cuts[v]
        assert hit == {e for e in aux if (e[0] in X) != (e[1] in X)}
        stats['queries'] += 1
        if score > 0:
            stats['steps'] += 1
            stats['multi'] += int(len(hit)>1)
            stats['deep'] += sum(0 < e[2] < 3 for e in hit)
            tour = Tour(n)
            for e in aux:
                tour.link(e, *e[:2])
            moved = set()
            for e in hit:
                tour.cut(e)
                if e[2] < 3:
                    req.update(e[:2])
            for a, b, i in hit:
                moved.add(tour.node[a if a in X else b].root())
            for root in moved:
                root.add(s)
            for a in V:
                assert tour.node[a].value() == s*int(a in X)
                y[a] += tour.node[a].value()
        else:
            hit = set()
        e = rng.choice(list(edges))
        a, b, w = edges[e]
        z = 1 << rng.randrange(6)
        edges[e] = a, b, z
        idx.path(a, b, price=z-w)
        req.update((a, b))


stats = Counter()
for seed in range(24):
    run(seed, stats)
print('M133', {key: stats[key] for key in ('queries', 'steps', 'multi', 'deep')})
