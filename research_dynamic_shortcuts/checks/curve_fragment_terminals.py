"""Incremental changes of the unrooted terminal tree using marked Euler corners."""
from collections import Counter, defaultdict
from random import Random
from curve_forest_rope import Node, link, cut, ends, weights, tokens

stats = Counter()


class Pruning:
    def __init__(self, n):
        self.n = n
        self.active, self.term = set(), set()
        self.tree = {}
        self.tours = [Node(token=(0, v, v), outer=True) for v in range(n)]

    def euler(self, x):
        return next(t for t in self.tours if (0, x, x) in tokens(t))

    def adjacency(self):
        g = defaultdict(list)
        for e in self.active:
            u, v = ends[e]
            g[u].append((v, e))
            g[v].append((u, e))
        return g

    def materialize(self, x, y):
        g = self.adjacency()
        stack = [(x, [x], [])]
        while stack:
            z, path, word = stack.pop()
            if z == y:
                return path, word
            for v, e in g[z]:
                if v not in path:
                    stack.append((v, path+[v], word+[e]))
        raise AssertionError('disconnected')

    def edge(self, a, b, insert):
        assert a != b
        for x, y in ((a, b), (b, a)):
            if insert:
                assert y not in self.tree[x]
                self.tree[x].add(y)
            else:
                self.tree[x].remove(y)
        stats['edits'] += 1

    def add(self, x):
        if x in self.term:
            return
        self.term.add(x)
        if x in self.tree:
            return
        seq = [a for e, a, b in tokens(self.euler(x))]
        pivot = seq.index(x)
        seq = seq[pivot:]+seq[:pivot]
        self.tree[x] = set()
        others = [u for u in seq if u != x and u in self.tree]
        if not others:
            return
        a, b = others[-1], others[0]
        ab = self.materialize(a, b)[0]
        ax = self.materialize(a, x)[0]
        bx = self.materialize(b, x)[0]
        index = (len(ab)+len(ax)-len(bx)-1)//2
        z = ab[index]
        if a != b:
            assert b in self.tree[a]
        if z not in self.tree or z == x:
            assert a != b and z not in (a, b)
            self.edge(a, b, False)
            self.tree[z] = set()
            self.edge(a, z, True)
            self.edge(b, z, True)
            stats['split'] += 1
        if z != x:
            self.edge(z, x, True)

    def drop(self, x):
        self.term.remove(x)
        while x not in self.term and len(self.tree[x]) <= 2:
            nei = sorted(self.tree[x])
            for y in nei:
                self.edge(x, y, False)
            del self.tree[x]
            if len(nei) == 2:
                self.edge(*nei, True)
                stats['merged'] += 1
            if len(nei) != 1:
                break
            x = nei[0]

    def toggle(self, e):
        a, b = ends[e]
        temp = {a, b}-self.term
        for u in sorted(temp):
            self.add(u)
        if e in self.active:
            self.edge(a, b, False)
            t = self.euler(a)
            self.tours.remove(t)
            self.tours.extend(cut(t, e))
            self.active.remove(e)
        else:
            x, y = self.euler(a), self.euler(b)
            self.tours.remove(x)
            self.tours.remove(y)
            self.tours.append(link(x, y, a, b, e))
            self.active.add(e)
            self.edge(a, b, True)
        for u in sorted(temp):
            self.drop(u)

    def verify(self):
        g, used = self.adjacency(), set()
        rest = set(range(self.n))
        todo = [x for x in rest if x not in self.term and len(g[x]) < 2]
        while todo:
            x = todo.pop()
            if x not in rest:
                continue
            rest.remove(x)
            for y, _ in g[x]:
                if y in rest and y not in self.term and sum(v in rest for v, _ in g[y]) < 2:
                    todo.append(y)
        keep = self.term | {u for u in rest if sum(y in rest for y, _ in g[u]) > 2}
        assert keep == set(self.tree)
        for x in keep:
            assert len(self.tree[x]) == sum(y in rest for y, _ in g[x])
            for y in self.tree[x]:
                if x < y:
                    path, seq = self.materialize(x, y)
                    assert not keep.intersection(path[1:-1])
                    assert used.isdisjoint(seq)
                    used.update(seq)
        assert used == {e for e in self.active if set(ends[e]) <= rest}
        stats['states'] += 1


def run(seed):
    rng, n = Random(seed), 38
    f = Pruning(n)
    for i in range(600):
        prior = stats['edits']
        if rng.random() < .33:
            x = rng.randrange(n)
            if x in f.term:
                f.drop(x)
            else:
                f.add(x)
        elif len(f.tours) == 1 or (f.active and rng.random() < .41):
            f.toggle(rng.choice(sorted(f.active)))
        else:
            t, u = rng.sample(f.tours, 2)
            e = i+1
            ends[e] = tuple(rng.choice([a for k, a, b in tokens(z) if not k]) for z in (t, u))
            weights[e] = rng.choice([0, 0, 1, 7])
            f.toggle(e)
        stats['max_changes'] = max(stats['max_changes'], stats['edits']-prior)
        f.verify()


weights[0] = 0
for seed in range(8):
    run(seed)
assert stats['max_changes'] <= 17
for k in sorted(stats):
    print(k, stats[k])
