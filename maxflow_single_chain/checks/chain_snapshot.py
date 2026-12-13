"""M122–123 two-level diagnostic. Exact positive dyadic pieces on tiny graphs.
The physical stream and the table stream are deliberately different.
"""
from collections import Counter
from random import Random

import test_integrated as base
from chain_blocks import BlockChain
from rooted import Rooted


def width(edges, side):
    return sum(w for a, b, w in edges.values() if (a in side) != (b in side))


def project(edges, rep):
    # Keep self-loops in the reference, so that a later split can expose them.
    return {e: (rep[a], rep[b], w) for e, (a, b, w) in edges.items()}


def pieces(edges, flip):
    # Exact recompression with optional nonphysical table churn.
    weights = Counter()
    for a, b, w in edges.values():
        if a != b:
            weights[min(a, b), max(a, b)] += w
    out = {}
    for (a, b), w in sorted(weights.items()):
        while w:
            z = w & -w
            w -= z
            if flip and z > 1:
                for i in range(2):
                    out[a, b, z, i] = a, b, z//2
            else:
                out[a, b, z, 0] = a, b, z
    return out


class Snapshot:
    expand = base.Layer.expand

    def __init__(self, V, edges, y, rng, stats, tree=None, forest=Rooted):
        self.V = sorted(V)
        self.idx = {v: i for i, v in enumerate(self.V)}
        self.stats = stats
        g = tuple((self.idx[a], self.idx[b], w) for a, b, w in edges.values())
        if tree is None:
            tree, skip = rng.choice(base.family(len(V), g))
        else:
            skip = ()
        self.f = f = forest(len(V), tree, g)
        for a, b in skip:
            f.mark(a)
            f.mark(b)
        self.edits = 0
        self.flip = False
        self.dx = {i: y[self.V[i]] - y[self.V[f.par[i]]] for i in f.cap.keys()-f.cut}
        self.stats['nonzero'] += sum(w != 0 for w in self.dx.values())
        self.stats['samples'] += 1
        self.rep = {}
        self.roots = set()
        self.edges = {}
        self.sync(V, edges, set(), initial=True)

    def sync(self, V, edges, requests, initial=False):
        f = self.f
        old, roots = self.rep, self.roots
        if not initial:
            assert set(old) <= V and V-old.keys() <= requests <= V
            edits = sum(self.edges.get(k) != edges.get(k) for k in self.edges.keys() | edges.keys())
            self.stats['table_edits'] += edits
            self.stats['requests'] += len(requests)
            self.stats['excess'] += max(0, edits-len(requests))
            for v in sorted(requests):
                if v in self.idx and self.idx[v] not in f.roots:
                    f.mark(self.idx[v])
                    self.stats['activation'] += 1
            self.flip = not self.flip
        self.edges = edges.copy()
        self.rep = {v: self.V[f.rep[self.idx[v]]] if v in self.idx else v for v in V}
        self.roots = set(self.rep.values())
        self.sides = {i: {self.V[u] for u in f.side(i)} for i in f.cap.keys()-f.cut}
        self.out = pieces(project(edges, self.rep), self.flip)
        if initial:
            return
        new = self.roots - roots
        assert requests <= self.roots and roots <= self.roots
        signal = new | {old[v] for v in (requests | new) if v in old}
        for v in old:
            if old[v] != self.rep[v]:
                assert self.rep[v] in new and old[v] in signal
                self.stats['renamed'] += 1
        return signal

    def verify(self, real):
        for i, X in self.sides.items():
            assert X.isdisjoint(self.roots)
            assert width(real, X) <= 2*self.f.cap[i]
        return project(real, self.rep)


class PhysicalChain(BlockChain):
    def install(self, j, snapshot=None):
        if snapshot is None:
            snapshot = self.read() if self.layers else self.y.copy()
        assert snapshot == self.y
        self.layers = self.layers[:j]
        for i in range(j, base.DEPTH):
            V, edges = (self.layers[-1].roots, self.layers[-1].out) if i else (self.V, self.edges)
            self.layers.append(Snapshot(V, edges, snapshot, self.rng, self.stats))
        self.bottom = {v: snapshot[v] for v in self.layers[-1].roots}

    def settle(self):
        if not self.clk.alerts:
            self.assert_state()
            return
        snapshot = self.read()
        assert snapshot == self.y
        requests = set()
        for e in sorted(self.clk.alerts):
            val = self.f(e, snapshot)
            if 64*base.J*abs(val-self.h[e]) > self.h[e]:
                self.h[e] = val
                a, b, w = self.edges[e]
                requests.update((a, b))
                if base.up(val) != w:
                    self.edges[e] = (a, b, base.up(val))
                    self.stats['weight'] += 1
        self.clk.alerts.clear()
        if requests:
            V, edges = self.V, self.edges
            reset = base.DEPTH+1
            for j, L in enumerate(self.layers):
                L.edits += len(requests)
                if L.edits > self.limits[j]:
                    self.stats['overflow'] += 1
                    self.cnt[j:] = [0]*(base.DEPTH-j)
                    reset = j
                    self.install(j, snapshot)
                    break
                requests = L.sync(V, edges, requests)
                V, edges = L.roots, L.out
            if reset > base.DEPTH:
                for v in self.layers[-1].roots:
                    self.bottom.setdefault(v, snapshot[v])
            self.clk.install(self.layers, reset)
        self.assert_state()

    def assert_state(self):
        super().assert_state()
        real = self.edges
        for L in self.layers:
            real = L.verify(real)
            assert pieces(real, False) == pieces(L.out, False)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    base.USE_CONES = True
    result, counts = base.solve(2, [(0, 1, 3)], 111, PhysicalChain)
    assert result == (3, [3], {0})
    assert all(counts[k] for k in ('move0', 'move1', 'move2', 'redraw0', 'redraw1',
                                    'weight', 'links', 'overflow', 'excess', 'renamed'))
