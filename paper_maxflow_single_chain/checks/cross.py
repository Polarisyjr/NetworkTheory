"""M133. Dynamic screening of the cuts of one fixed tree. Integer arithmetic."""


class Buckets:
    def __init__(self, order, lo, hi, limit):
        self.lo, self.hi, self.limit = lo, hi, limit
        self.tags = set()
        self.shift = 0, 0, 0
        self.minimum = 0
        if hi == lo+1:
            self.values = {0: (0, order[lo])}
        else:
            self.mid = (lo+hi)//2
            self.left = Buckets(order, lo, self.mid, limit)
            self.right = Buckets(order, self.mid, hi, limit)
            self.pull()

    def apply(self, count, price, score):
        self.minimum += count
        self.shift = tuple(a+b for a, b in zip(self.shift, (count, price, score)))
        self.values = {i: (s+score-price, e) for i, (s, e) in self.values.items()}

    def pull(self):
        self.minimum = min(self.left.minimum, self.right.minimum)
        self.values = {}
        for kid in (self.left, self.right):
            for i, val in kid.values.items():
                j = i+kid.minimum-self.minimum
                if j <= self.limit and (j not in self.values or val > self.values[j]):
                    self.values[j] = val

    def add(self, l, r, count, price, score, edge):
        if self.hi <= l or r <= self.lo:
            return
        if l <= self.lo and self.hi <= r:
            self.apply(count, price, score)
            if count == 1:
                assert edge not in self.tags
                self.tags.add(edge)
            elif count == -1:
                self.tags.remove(edge)
            return
        # Counts shift with scores, reporting lists stay on canonical nodes.
        for kid in (self.left, self.right):
            kid.apply(*self.shift)
            kid.add(l, r, count, price, score, edge)
        self.shift = 0, 0, 0
        self.pull()

    def report(self, i):
        node = self
        while True:
            yield from node.tags
            if node.lo+1 == node.hi:
                break
            node = node.left if i < node.mid else node.right


class Cross:
    def __init__(self, par, limit):
        self.limit = limit
        self.p = par
        child = [[] for _ in par]
        for v, p in enumerate(par):
            if v:
                child[p].append(v)
        bfs = [0]
        self.depth = [0]*len(par)
        for v in bfs:
            for u in child[v]:
                bfs.append(u)
                self.depth[u] = self.depth[v]+1
        size = [1]*len(par)
        for v in reversed(bfs[1:]):
            size[par[v]] += size[v]
        order, todo = [], [(0, 0)]
        self.head, self.pos = {}, {}
        while todo:
            v, h = todo.pop()
            self.head[v], self.pos[v] = h, len(order)
            order.append(v)
            if child[v]:
                heavy = max(child[v], key=size.__getitem__)
                todo.extend((u, u) for u in child[v] if u != heavy)
                todo.append((heavy, h))
        self.trees = [Buckets(order, 1, len(order), limit) for _ in (1, -1)]

    def path(self, a, b, count=0, price=0, score=0, edge=None):
        def add(l, r):
            for sign, tree in zip((1, -1), self.trees):
                tree.add(l, r, count, price, sign*score, edge)
        assert not score or b == 0
        while self.head[a] != self.head[b]:
            if self.depth[self.head[a]] < self.depth[self.head[b]]:
                a, b = b, a
            h = self.head[a]
            add(self.pos[h], self.pos[a]+1)
            a = self.p[h]
        i, j = sorted((self.pos[a], self.pos[b]))
        if i != j:
            add(i+1, j+1)

    def best(self):
        entries = [(s, v, sign) for sign, t in zip((1, -1), self.trees)
                   for j, (s, v) in t.values.items() if j+t.minimum <= self.limit]
        if entries:
            score, v, sign = max(entries)
            hit = list(self.trees[0].report(self.pos[v]))
            assert len(hit) == len(set(hit)) <= self.limit
            return score, v, sign, set(hit)
