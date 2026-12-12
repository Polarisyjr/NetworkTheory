"""M132. Slow forest replay with real Euler tour cuts and explicit quotients."""
from collections import Counter
from random import Random
from local_rooted import LocalRooted
from tour import Tour


def width(G, X):
    return sum(w for a, b, w in G if (a in X) != (b in X))


def tv(G, x):
    return sum(w*abs(x[a]-x[b]) for a, b, w in G)


def project(G, rep):
    return [(rep[a], rep[b], w) for a, b, w in G if rep[a] != rep[b]]


class Layer:
    def __init__(self, V, G, y, opt, rng, top=False):
        self.top = top
        self.src = sorted(V)
        self.idx = idx = {v: i for i, v in enumerate(self.src)}
        self.c = {}
        self.ties = {}
        for v in self.src:
            c = v if top else len(y)
            if not top:
                y[c], opt[c], self.ties[v] = y[v], opt[v], c
            self.c[idx[v]] = c
        edges = [(idx[a], idx[b], w) for a, b, w in G]
        rng.shuffle(edges)
        part = list(range(len(V)))
        tree = []
        for a, b, _ in edges:
            i, j = part[a], part[b]
            if i != j:
                tree.append((a, b))
                part = [j if z == i else z for z in part]
        assert len(tree) == len(V)-1
        self.f = LocalRooted(len(V), tree, edges)
        for v in self.src:
            if rng.randrange(5 if top else 4) == 0:
                self.f.mark(idx[v])
        self.fresh = set()
        self.refresh()

    def refresh(self):
        self.rep = {v: self.c[self.f.rep[i]] if self.top or v in self.ties else v
                    for v, i in self.idx.items()}
        self.rep.update({v: v for v in self.fresh})
        self.roots = {self.c[i] for i in self.f.roots} | self.fresh
        if not self.top:
            self.roots |= self.idx.keys()-self.ties.keys()
        self.edges = {(self.c[i], self.c[self.f.par[i]]): 2*w
                      for i, w in self.f.cap.items() if i not in self.f.cut}

    def activate(self, req, release):
        old, roots = self.rep, self.roots
        for v in req:
            if v in self.idx:
                self.f.mark(self.idx[v])
            elif v not in old:
                self.fresh.add(v)
        for v in release:
            assert v in req
            del self.ties[v]
        self.refresh()
        added = self.roots-roots
        assert len(added) <= 5*len(req & old.keys())+len(req-old.keys())
        affected = {old[v] for v in req if v in old}
        for v in old:
            if old[v] != self.rep[v]:
                assert old[v] in affected and self.rep[v] in added
        return affected | added

    def check(self, V, G, x, stats):
        assert V <= self.rep.keys()
        stats['empty'] += len(self.roots-{self.rep[v] for v in V})
        for v, c in self.ties.items():
            assert x[v] == x[c]
        adj = {v: [] for v in set(self.rep) | set(self.c.values())}
        for a, b in list(self.edges)+list(self.ties.items()):
            adj[a].append(b)
            adj[b].append(a)
        for (a, b), price in self.edges.items():
            seen, todo = {a}, [a]
            for u in todo:
                for v in adj[u]:
                    if v not in seen and {v, u} != {a, b}:
                        seen.add(v)
                        todo.append(v)
            if seen & self.roots:
                seen = {b}
                todo = [b]
                for u in todo:
                    for v in adj[u]:
                        if v not in seen and {v, u} != {a, b}:
                            seen.add(v)
                            todo.append(v)
            assert not (seen & self.roots) and width(G, seen) <= price
        Q = project(G, self.rep)
        U = sum(w*abs(x[a]-x[b]) for (a, b), w in self.edges.items())
        assert abs(tv(Q, x)-tv(G, x)) <= U
        return {self.rep[v] for v in V}, Q


def run(seed, stats):
    rng = Random(seed)
    n, d = 28, 4
    V = set(range(n))
    G = [(rng.randrange(b), b, 2**rng.randrange(6)) for b in range(1, n)]
    G += [tuple(rng.sample(range(n), 2))+(2**rng.randrange(6),) for _ in range(36)]
    y = {i: rng.randrange(-15, 16) for i in V}
    opt = {i: rng.randrange(-9, 10) for i in V}
    layers = []
    req = set()
    release = [set() for _ in range(d)]
    rebuild = 0
    for step in range(51):
        points, Q = V, G
        old = layers
        layers = []
        for i in range(d):
            if i >= rebuild:
                stats['redraw_over_pin'] += len(release[i])
                layer = Layer(points, Q, y, opt, rng, i == 0)
            else:
                layer = old[i]
                req = layer.activate(req, release[i])
                stats['pins'] += len(release[i])
            layers.append(layer)
            x = {v: opt[v]-y[v] for v in y}
            points, Q = layer.check(points, Q, x, stats)
        if step == 50:
            break
        top = layers[0]
        options = []
        for e, u in top.f.cap.items():
            A = top.f.post[e]
            for side in (A, V-A):
                if 0 < len(side & top.roots) <= 4:
                    options.append((e, side, u))
        e, side, u = rng.choice(options)
        stats['deleted'] += int(e in top.f.cut)
        stats['moved'] += len(side & top.roots)
        stats['steps'] += 1
        supernode = len(y)
        tour = Tour(supernode+1)
        nodes = set(V)
        for layer in layers:
            nodes |= set(layer.c.values())
            for a, b in list(layer.edges)+list(layer.ties.items()):
                tour.link((a, b), a, b)
        for v in layers[-1].roots:
            tour.link((v, supernode), v, supernode)
        # Attach components without physical preimages to the bookkeeping star.
        for v in nodes:
            if not tour.connected(v, supernode):
                assert not any(tour.connected(v, a) for a in V)
                tour.link((v, supernode), v, supernode)
            tour.node[v].val = y[v]
        release = [set() for _ in range(d)]
        for v in side & top.roots:
            for i in range(1, d):
                if v in layers[i].ties:
                    tour.cut((v, layers[i].ties[v]))
                    release[i].add(v)
                    stats['deep'] += int(i > 1)
                    break
            else:
                tour.cut((v, supernode))
                stats['terminal'] += 1
        if e not in top.f.cut:
            tour.cut((e, top.f.par[e]))
        delta = rng.choice((-3, -1, 1, 3))
        changed = {tour.node[v].root() for v in side & top.roots}
        if e not in top.f.cut:
            changed.add(tour.node[e if e in side else top.f.par[e]].root())
        assert len(changed) <= 5
        for comp in changed:
            comp.add(delta)
        new = {v: tour.node[v].value() for v in nodes}
        assert all(new[v]-y[v] == delta*int(v in side) for v in V)
        drift = sum(w*abs((new[a]-y[a])-(new[b]-y[b]))
                    for layer in layers for (a, b), w in layer.edges.items())
        assert drift == (0 if e in top.f.cut else 2*u*abs(delta))
        y.update(new)
        rebuild = rng.choice((d, d, d, d, 3, 2, 1, 0))
        req = side & top.roots
        if rng.randrange(2):
            t = rng.randrange(len(G))
            a, b, w = G[t]
            G[t] = a, b, 2**rng.randrange(6)
            req |= {a, b}


if __name__ == "__main__":
    stats = Counter()
    for seed in range(20):
        run(seed, stats)
    assert min(stats[k] for k in ('empty', 'deleted', 'pins', 'deep', 'terminal', 'redraw_over_pin')) > 0
    print('M132', sorted(stats.items()))
