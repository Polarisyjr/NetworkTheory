"""M141. Check prefix degree/gradient sums and exact support of a unit move."""
from collections import Counter
from random import Random
from tour import Node, Tour, rotate, join, concat
from test_pins import Layer, width


class Total(Node):
    def __init__(self, v, e=None):
        super().__init__(v, e)
        self.dg = self.dw = self.g = self.w = 0

    def update(self, g, w):
        self.dg += g
        self.dw += w
        x = self
        while x:
            x.pull()
            x = x.p

    def pull(self):
        super().pull()
        self.g, self.w = self.dg, self.dw
        for y in (self.l, self.r):
            if y:
                self.g += y.g
                self.w += y.w


class Aggregate(Tour):
    def __init__(self, n):
        self.node = [Total(i) for i in range(n)]
        self.edges = {}

    def link(self, e, u, v):
        assert e not in self.edges and not self.connected(u, v)
        a, b = Total(u, e), Total(v, e)
        self.edges[e] = a, b
        p, q = rotate(self.node[u]), rotate(self.node[v])
        concat(join(p, a, q), b)


def check(seed, stats):
    rng = Random(seed)
    n, d = 20, 3
    V = set(range(n))
    G = [(rng.randrange(v), v, 1 << rng.randrange(5)) for v in range(1, n)]
    G += [tuple(rng.sample(range(n), 2))+(1 << rng.randrange(5),) for _ in range(25)]
    y = {v: rng.randrange(20) for v in V}
    opt = {v: rng.randrange(20) for v in V}
    layers, reset = [], 0
    release = [set() for _ in range(d)]
    req = set()
    for step in range(41):
        points, Q = V, G
        rep = {v: v for v in V}
        groups = [rep]
        for i in range(d):
            if i >= reset:
                stats['redrawn'] += len(release[i])
                L = Layer(points, Q, y, opt, rng)
                layers[i:] = [L]
            else:
                L = layers[i]
                req |= release[i]
                req = L.activate(req, release[i])
                stats['release'] += len(release[i])
            points, Q = L.check(points, Q, {v: opt[v]-y[v] for v in y}, stats)
            rep = {v: L.rep[r] for v, r in rep.items()}
            groups.append(rep)
        if step == 40:
            return
        g = [rng.randrange(-100, 101) for _ in V]
        g[0] -= sum(g)
        prefix = Aggregate(len(y))
        for v in V:
            prefix.node[v].update(g[v], 0)
        candidates = []
        edge_log = []
        for i, rep in enumerate(groups):
            physical = {v: {u for u in V if rep[u] == v} for v in set(rep.values())}
            # Fixed physical anchors chosen arbitrarily inside each endpoint block.
            updates = []
            for a, b, w in G:
                if rep[a] != rep[b]:
                    t = rng.choice((w, 2*w))
                    for u in (a, b):
                        x = rng.choice(sorted(physical[rep[u]]))
                        updates.append((x, t))
            for x, w in updates:
                prefix.node[x].update(0, w)
            for v, side in physical.items():
                z = prefix.node[v].root()
                assert all(prefix.connected(v, a) == (a in side) for a in V)
                assert z.g == sum(g[a] for a in side)
                assert width(G, side) <= z.w <= 2*width(G, side)
                stats['checked'] += 1
                if 8*abs(z.g) > z.w:
                    candidates.append((i, v, side))
            for x, w in updates:
                prefix.node[x].update(0, -w)
            if i < d:
                L = layers[i]
                for e in list(L.edges)+list(L.ties.items()):
                    prefix.link(e, *e)
                    edge_log.append(e)
        for e in reversed(edge_log):
            prefix.cut(e)
        assert all(prefix.node[v].root().g == g[v] for v in V)
        assert candidates
        i, v, side = rng.choice(candidates)
        stats['level'+str(i)] += 1
        supernode = len(y)
        tour = Tour(supernode+1)
        nodes = set(V)
        for L in layers:
            nodes |= set(L.c.values())
            for e in list(L.edges)+list(L.ties.items()):
                tour.link(e, *e)
        for r in layers[-1].roots:
            tour.link((r, supernode), r, supernode)
        for u in nodes:
            if not tour.connected(u, supernode):
                assert not any(tour.connected(u, a) for a in V)
                tour.link((u, supernode), u, supernode)
            tour.node[u].val = y[u]
        release = [set() for _ in range(d)]
        for j in range(i, d):
            if v in layers[j].ties:
                tour.cut((v, layers[j].ties[v]))
                release[j].add(v)
                stats['skip'] += int(j > i)
                break
        else:
            tour.cut((v, supernode))
            stats['terminal'] += 1
        tour.node[v].root().add(1)
        diff = {u: tour.node[u].value()-y[u] for u in nodes}
        assert {u for u in V if diff[u]} == side
        assert all(diff[a] == diff[b] for L in layers for a, b in L.edges)
        for u in nodes:
            y[u] += diff[u]
        reset = rng.choice((0, 1, 2, 3, 3, 3, 3))
        e = rng.randrange(len(G))
        a, b, _ = G[e]
        G[e] = a, b, 1 << rng.randrange(5)
        req = {a, b}


stats = Counter()
for seed in range(16):
    check(seed, stats)
assert all(stats[k] for k in ('level0', 'level1', 'level2', 'level3', 'skip', 'release',
                              'terminal', 'redrawn', 'empty'))
print('M141', sorted(stats.items()))
