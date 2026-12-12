"""Exact comparison with snapshots and the old replaying M117 detector."""
from random import Random
from blocks import Blocks
from boundary import Boundary
from test_blocks import audit, explicit


class Checked(Boundary):
    def __init__(self, *args):
        super().__init__(*args)
        self.snap = [[0]*len(self.current.node) for _ in self.windows]
        self.pending = [0]*self.levels
        self.consumed = 0

    def move(self, separate, adds):
        self.pending = [size+1 for size in self.pending]
        hits = super().move(separate, adds)
        assert self.pending == [self.time % (1<<j) for j in range(self.levels)]
        assert self.consumed + sum(self.pending) == self.levels*self.time
        return hits

    def finish(self, level):
        assert self.pending[level] == 1 << level
        self.consumed += self.pending[level]
        self.pending[level] = 0
        return super().finish(level)

    def displacements(self, w):
        out = super().displacements(w)
        j = self.windows.index(w)
        cur = [v.value() for v in self.current.node]
        for i, v in enumerate(self.current.node):
            assert out[v.root()] == cur[i]-self.snap[j][i]
        self.snap[j] = cur
        return out

    def enumerate_cut(self, dc, labels):
        def color(v):
            return labels[self.current.node[v].root()]
        old = dc.ends.copy()
        target = {e for (kind, e), (a, b) in old.items()
                  if kind == 'real' and color(a) != color(b)}
        got = super().enumerate_cut(dc, labels)
        assert target == got and old == dc.ends
        assert dc.f[0].node[0].root().any < 4
        assert all(v.flags < 4 for v in dc.f[0].node)
        return got


def exercise(n, m, horizon, tol):
    rng = Random(154+n)
    weights = (1, 8, 16)
    tree = {i: (rng.randrange(i), i) for i in range(1, n)}
    edges = {i: (*rng.sample(range(n), 2), rng.choice(weights)) for i in range(m)}
    edges[m] = (0, 0, 1)
    init = n, tree, edges, weights, horizon, tol
    new = Checked(*init, Random(155))
    old = Blocks(*init, Random(155))
    assert not new.log and not new.past
    y = [0]*n
    last = set()
    reads = {i: 0 for i in edges}
    forced = reused = 0
    for t in range(horizon):
        if t % 4 == 0:
            # Replace one key repeatedly before the same motion. Some
            # replacements reverse the orientation or move the endpoints.
            e = rng.choice(list(tree))
            for _ in range(4):
                a, b = explicit(tree, n, {e})
                tree[e] = (rng.choice(a), rng.choice(b))[::rng.choice((1, -1))]
                for det in new, old:
                    det.exchange([e], {e: tree[e]})
                reused += 1
        if t % 5 == 0:
            i = min(last) if last else rng.randrange(m)
            if i in edges:
                del edges[i], reads[i]
                for det in new, old:
                    det.edit(i, None)
            if t % 15 or not edges:
                a, b = rng.sample(range(n), 2)
                edges[i] = (a, b, rng.choice(weights))
                reads[i] = y[a]-y[b]
                for det in new, old:
                    det.edit(i, edges[i])
        cut = rng.sample(list(tree), rng.randrange(min(n, 6)))
        if t % 31 == 0:
            cut = list(tree)
        adds = []
        for part in explicit(tree, n, cut):
            z = rng.randrange(-33, 35)
            if t % 17 == 0:
                z *= 10**6
            adds.append((rng.choice(part), z))
            for i in part:
                y[i] += z
        last = new.move(cut, adds)
        assert last == old.move(cut, adds)
        assert y == [x.value() for x in new.current.node]
        assert new.tree == tree and new.edges == edges
        for window in new.windows:
            assert window.changed <= edges.keys()
            assert window.born <= tree.keys() and len(window.dead) == len(window.born)
        for i, (a, b, w) in edges.items():
            if w*abs(y[a]-y[b]-reads[i]) > tol:
                assert i in last
                forced += 1
            if i in last:
                reads[i] = y[a]-y[b]
        if t % 17 == 0:
            for dc in new.graph.values():
                audit(dc)
    s = new.stats
    assert forced and reused and s['exclude']
    assert s['probes'] == s['marks']+2*s['reported']
    assert s['pieces'] == s['blocks']+s['boundary']
    for k in ('blocks', 'reported', 'exclude', 'pieces'):
        assert s[k] == old.stats[k]
    print('steps, named relinks, forced, pieces, reports, probes',
          horizon, reused, forced, s['pieces'], s['reported'], s['probes'])


def boundary_weight():
    # Edit at the exact left edge of a length-2 block. The two unit
    # blocks do not detect the edge. The parent block must detect it.
    class Draw:
        def __init__(self):
            self.j = 0

        def randrange(self, cap):
            self.j += 1
            return 0

    det = Checked(2, {1: (0, 1)}, {0: (0, 1, 1)}, (1, 2), 4, 96, Draw())
    for _ in range(2):
        assert not det.move([], [(0, -8)])
    det.edit(0, (0, 1, 2))
    assert not det.move([1], [(0, 5)])
    assert det.move([1], [(0, 5)]) == {0}
    print('left-boundary weight, whole-tree shift and parent-only hit OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    boundary_weight()
    exercise(8, 23, 119, 5)
    exercise(17, 44, 177, 4096)
