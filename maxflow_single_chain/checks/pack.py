"""M121. Each real port is used once. Forest 0 is the first forest."""
from tour import Connectivity


class ReportLinks(dict):
    # Observe the one possible replacement on a level-zero HDT tree deletion.
    last = None

    def __setitem__(self, e, value):
        self.last = e
        super().__setitem__(e, value)


class Pack:
    def __init__(self, n, edges, starts, k):
        assert 0 in starts and all(0 <= i < n for i in starts)
        assert len({i for z in edges.values() for i in z}) == 2*len(edges)
        assert all(e >= 0 and 0 <= u < v < n for e, (u, v) in edges.items())
        self.n, self.k = n, k
        self.edges, self.starts = edges.copy(), set(starts)
        self.dc, self.rank = [], {e: k for e in edges}
        self.changed = set()
        self.ops = 0
        for j in range(k):
            g = Connectivity(n)
            g.f[0].edges = ReportLinks()
            self.dc.append(g)
            run = 0
            for i in range(n):
                if i in starts:
                    run = 1
                else:
                    run += 1
                    g.insert(-i, i-1, i)
                assert run <= k
            for e, (u, v) in edges.items():
                if self.rank[e] == k:
                    g.insert(e, u, v)
                    if e in g.f[0].edges:
                        self.rank[e] = j

    def extract(self, j, e):
        # Remove e from this graph. A replacement moves from a later
        # forest or from the unselected set. Its later copies must go.
        while True:
            g = self.dc[j]
            links = g.f[0].edges
            links.last = None
            g.delete(e)
            self.ops += 1
            e = links.last
            if e is None:
                return
            old = self.rank[e]
            assert j < old
            self.rank[e] = j
            self.changed.add(e)
            for i in range(j+1, old):
                self.dc[i].delete(e)
                self.ops += 1
                assert e not in self.dc[i].ends
            if old == self.k:
                return
            j = old

    def split(self, pos):
        assert 0 < pos < self.n and pos not in self.starts
        self.changed.clear()
        self.starts.add(pos)
        for j in range(self.k):
            self.extract(j, -pos)
        return self.changed.copy()

    def delete(self, e):
        self.changed = {e}
        del self.edges[e]
        old = self.rank.pop(e)
        for j in range(old):
            self.dc[j].delete(e)
            self.ops += 1
        if old < self.k:
            self.extract(old, e)
        return self.changed.copy()

    def grade(self, e):
        r = self.rank[e]
        if r == self.k:
            return None  # unexposed loop
        return 0 if r == 0 else 1 << (r.bit_length()-1)


class Projection:
    """A separate copy for one grade and one earlier forest. No changes to the packing."""
    def __init__(self, pack, q, j):
        from tour import Tour
        assert 0 <= j < q <= pack.k and q & (q-1) == 0
        self.pack, self.q, self.j = pack, q, j
        self.g, self.tree = Connectivity(pack.n), Tour(pack.n)
        for i in range(1, pack.n):
            if i not in pack.starts:
                self.attach(-i, (i-1, i))
        self.sync(pack.edges)

    def attach(self, e, ends):
        self.tree.link(e, *ends)
        self.g.insert(('basis', e), *ends)

    def sync(self, changed, split=None):
        if split is not None:
            self.tree.cut(-split)
            self.g.delete(('basis', -split))
        for e in changed:
            if e in self.tree.edges:
                self.tree.cut(e)
                self.g.delete(('basis', e))
            if ('real', e) in self.g.ends:
                self.g.delete(('real', e))
        for e in changed:
            if e not in self.pack.edges:
                continue
            ends = self.pack.edges[e]
            if self.pack.rank[e] == self.j:
                self.attach(e, ends)
            if self.pack.grade(e) == self.q:
                self.g.insert(('real', e), *ends)

    def report(self, code):
        from blocks import Labels, crossing_edges
        graph = {}
        for e in code:
            assert e >= 0
            self.tree.cut(e)
            self.g.delete(('basis', e))
        for e in code:
            a, b = (self.tree.node[i].root() for i in self.pack.edges[e])
            graph.setdefault(a, []).append(b)
            graph.setdefault(b, []).append(a)
        colors = Labels(self.tree)
        for a in graph:
            if a in colors:
                continue
            colors[a] = 0
            stack = [a]
            while stack:
                b = stack.pop()
                for c in graph[b]:
                    if c not in colors:
                        colors[c] = 1-colors[b]
                        stack.append(c)
                    assert colors[c] != colors[b]
        found = crossing_edges(self.g, colors)
        for e in code:
            self.attach(e, self.pack.edges[e])
        return found
