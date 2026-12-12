"""Check the M138 cut graph against the actual forest and terminal tests."""
from collections import Counter
from random import Random
from chain_snapshot import Snapshot, width
from local_rooted import LocalRooted


def sides(V):
    ids = sorted(V)
    for mask in range(1, 1 << (len(ids)-1)):
        yield frozenset(x for i, x in enumerate(ids) if (mask >> i) & 1)


def run(seed, counts):
    rng = Random(seed)
    n = 8
    V = set(range(n))
    y = [0]*n
    edges = {i: (i, rng.randrange(i), 1 << rng.randrange(4)) for i in range(1, n)}
    for i in range(n, 2*n):
        edges[i] = *rng.sample(range(n), 2), 1 << rng.randrange(5)
    layers, req, old = [], set(), {}
    for step in range(22):
        # On the first interval all suffix forests start empty.
        depth = 0 if not step else (3 if step < 4 else rng.choice((0, 1, 2, 3, 3)))
        points, table, real = V, edges, edges
        rep = {v: v for v in V}
        forest = []
        for i in range(3):
            if i >= depth:
                tree = [(v, rng.randrange(v)) for v in range(1, len(points))]
                layer = Snapshot(points, table, y, rng, counts, tree, LocalRooted)
                if step:
                    for v in range(1, len(points)):
                        if rng.randrange(3) == 0:
                            layer.f.mark(v)
                    layer.sync(points, table, set(), initial=True)
                layers[i:] = [layer]
            else:
                layer = layers[i]
                req = layer.sync(points, table, req)
            for v, side in layer.sides.items():
                a, b = layer.V[v], layer.V[layer.f.par[v]]
                lifted = {x for x in V if rep[x] in side}
                p = 2*layer.f.cap[v]
                assert width(edges, lifted) <= p
                forest.append((a, b, p, lifted))
            real = layer.verify(real)
            rep = {x: layer.rep[u] for x, u in rep.items()}
            points, table = layer.roots, layer.out
        # Independent terminal upper approximation, choose a common denominator 2.
        factor = rng.choice((2, 3, 4))
        def terminal(X):
            return factor*width(table, X)
        def graph(X):
            return terminal(X)+sum(2*p for a, b, p, _ in forest if (a in X) != (b in X))
        assert len(forest)+len(points) == n
        tests = []
        for a, b, p, X in forest:
            assert graph(X) == 2*p
            tests.append((X, 2*p))
        for Y in sides(points):
            X = {x for x in V if rep[x] in Y}
            assert graph(X) == terminal(Y)
            tests.append((X, terminal(Y)))
        new = {}
        for X in sides(V):
            w = width(edges, X)
            c = sum(p for a, b, p, _ in forest if (a in X) != (b in X))
            u = width(real, X)
            assert abs(u-w) <= c
            assert 2*w <= graph(X) <= 4*w+6*c
            if depth == 3:
                assert c <= old[X]
                counts['monotone'] += 1
            if step < 4:
                assert not any(L.sides for L in layers[1:])
            new[X] = c
            counts['cuts'] += 1
        old = new
        for j in (1, 2, 4, 8):
            g = [rng.randrange(-4, 5) for v in V]
            g[0] -= sum(g)
            def demand(X):
                return 2*j*abs(sum(g[x] for x in X))
            local = max(demand(X)-price for X, price in tests)
            global_max = max(demand(X)-graph(X) for X in new)
            assert (local <= 0) == (global_max <= 0)
            counts['none' if local <= 0 else 'found'] += 1
            counts['tie'] += int(local == 0)
        e = rng.choice(list(edges))
        a, b, w = edges[e]
        edges[e] = a, b, 1 << rng.randrange(5)
        req = {a, b}


totals = Counter()
for seed in range(16):
    run(seed, totals)
print('M138', {k: totals[k] for k in ('cuts', 'monotone', 'none', 'found', 'tie')})
