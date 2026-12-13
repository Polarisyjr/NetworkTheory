"""Slow reference for M126. Recompute all virtual paths after each insertion."""
from collections import Counter
from rooted import Rooted


class LocalRooted(Rooted):
    def decompose(self, V):
        # Only set the static tree root. There is no centroid hierarchy.
        self.chain[0] = [0]
        self.hist = [[len(V)] for _ in V]
        self.heavy = 0

    def centroid(self, block):
        par, order = self.bfs(min(block), block)
        size = Counter()
        for v in reversed(order):
            size[v] += 1
            if 2*size[v] >= len(block):
                return v
            size[par[v]] += size[v]
        raise AssertionError

    def insert(self, v):
        before = getattr(self, 'rep', None)
        roots = getattr(self, 'roots', set())
        self.roots = roots | {v} | {self.lca(v, x) for x in roots}
        assert len(self.roots-roots) <= 2
        self.choice = {}
        for x in self.roots-{0}:
            path = [x]
            while self.par[path[-1]] not in self.roots:
                path.append(self.par[path[-1]])
            f = min(path, key=lambda i: (self.cap[i], i))
            self.choice.update(dict.fromkeys(path, f))
        cut = set(self.choice.values())
        assert self.cut <= cut and len(cut)+1 == len(self.roots)
        self.cut = cut
        self.rep = {}
        for x in self.roots:
            todo = [x]
            for u in todo:
                assert u not in self.rep
                self.rep[u] = x
                for w in self.adj[u]:
                    child = w if self.par[w] == u else u
                    if child not in cut and w not in self.rep:
                        todo.append(w)
        assert len(self.rep) == self.n
        if before:
            assert all(before[x] == before[v] for x in self.roots-roots)
            for x, r in self.rep.items():
                if r != before[x]:
                    assert r in self.roots-roots and before[x] == before[v]

    def mark(self, v):
        if not hasattr(self, 'rep'):
            self.insert(v)
            return
        if v in self.roots:
            return
        before = self.rep
        roots = self.roots
        n = sum(x == before[v] for x in before.values())
        self.insert(v)
        for r in self.roots-roots:
            block = {x for x in self.rep if self.rep[x] == r}
            if 2*len(block) > n:
                self.heavy += 1
                center = self.centroid(block)
                self.insert(center)
                for x in self.adj[center]:
                    if x in block:
                        _, part = self.bfs(x, block-{center})
                        assert 2*len(part) <= len(block)
                break
        assert len(self.roots-roots) <= 4
        assert all(before[x] == before[v] for x in self.roots-roots)
        sizes = Counter(self.rep.values())
        for x, r in self.rep.items():
            if before[x] != r:
                h = self.hist[x]
                h.append(sizes[r])
                if len(h) >= 3:
                    assert 2*h[-1] <= h[-3]
