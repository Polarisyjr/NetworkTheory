"""Exact counters and weighted rank selection under adaptive expression/leaf replacement."""
from collections import Counter
from fractions import Fraction
from random import Random

totals = Counter()


class Node:
    def __init__(self, store, index=None, length=0, children=()):
        self.uid = store.serial
        store.serial += 1
        self.pending = 0
        self.index = index
        self.parents = set()
        self.children = children
        self.jump = []
        if index is None:
            self.length = sum(c.length for c, _ in children)
            for c, _ in children:
                c.parents.add(self)
            heavy = max(children, key=lambda t: t[0].length)[0]
            self.jump.append(heavy)
            while len(self.jump[-1].jump) >= len(self.jump):
                self.jump.append(self.jump[-1].jump[len(self.jump)-1])
        else:
            self.length = length
        assert self.length > 0
        store.live[self.uid] = self

    def rank(self, i):
        # Children sorted heavy first in the sampling order only.
        v, turns, probes = self, 0, 0
        assert 0 <= i < v.length
        while v.children:
            for j in reversed(range(len(v.jump))):
                if j < len(v.jump):
                    probes += 1
                    if v.jump[j].length > i:
                        v = v.jump[j]
            if v.children:
                h, l = sorted(v.children, key=lambda t: -t[0].length)
                i -= h[0].length
                assert 0 <= i < l[0].length
                v = l[0]
                turns += 1
        assert turns < self.length.bit_length()
        return v.index, probes

    def counts(self, signed):
        # Slow independent oracle. Never expand a repeated subexpression exponentially.
        order, todo = {}, [self]
        while todo:
            v = todo.pop()
            if v.uid not in order:
                order[v.uid] = v
                todo.extend(c for c, _ in v.children)
        multiplier, result = Counter({self: 1}), Counter()
        for i in sorted(order, reverse=True):
            v = order[i]
            if v.children:
                for c, s in v.children:
                    multiplier[c] += multiplier[v]*(s if signed else 1)
            else:
                result[v.index] += multiplier[v]
        return result


class Store:
    def __init__(self, weights):
        self.live, self.serial = {}, 0
        self.leaves = [Node(self, i, w) for i, w in enumerate(weights)]
        self.written, self.exact = Counter(), Counter()
        self.retired = 0

    def join(self, u, v, sign=1):
        return Node(self, children=((u, 1), (v, sign)))

    def inject(self, root, x):
        root.pending += x
        for i, n in root.counts(True).items():
            self.exact[i] += x*n

    def reset(self, updates):
        gone, queue = {}, [self.leaves[i] for i in updates]
        while queue:
            v = queue.pop()
            if v.uid not in gone:
                gone[v.uid] = v
                queue.extend(v.parents)
        for uid in sorted(gone, reverse=True):
            v = self.live.pop(uid)
            assert not v.parents
            self.retired += 1
            for c, sign in v.children:
                c.pending += sign*v.pending
                c.parents.discard(v)
            if v.index is not None:
                i = v.index
                self.written[i] += v.pending
                assert self.written[i] == self.exact[i]
                self.leaves[i] = Node(self, i, updates[i])
        assert self.serial == self.retired+len(self.live)

    def verify(self):
        flow = self.written.copy()
        for v in self.live.values():
            if v.pending:
                for i, n in v.counts(True).items():
                    flow[i] += n*v.pending
        assert all(flow[i] == self.exact[i] for i in range(len(self.leaves)))


def stress():
    db = Store([1, 1, 7, 1])
    x, y, z, w = db.leaves
    # Signed copies cancel exactly but sampling sees both child slots.
    a = db.join(x, y)
    for _ in range(180):
        a = db.join(a, a)
    b = db.join(db.join(a, a, -1), z)
    assert b.length == (1 << 182)+7
    assert b.rank(b.length-1)[0] == 2
    db.inject(b, 17)
    db.inject(a, -3)
    db.reset({0: 13, 2: 9})
    db.verify()
    assert db.written[0] == -3*(1 << 180) and db.written[2] == 17
    assert y.pending == db.written[0]
    totals['repeated_bits'] = b.length.bit_length()
    a = y
    for j in range(16384):
        a = db.join(w, a, (-1)**j)
    i, probes = a.rank(0)
    assert i == 3 and probes <= 20
    db.inject(a, 23)
    db.reset({1: 2})
    db.verify()
    totals['spine_probes'] = probes
    totals['spine_depth'] = 16384


def adaptive(seed):
    rng = Random(seed)
    n = 36
    db = Store([rng.randint(1, 10) for _ in range(n)])
    unseen = Counter()
    peak = Fraction(0)
    for step in range(300):
        while len(db.live) < 85:
            u, v = rng.choices(list(db.live.values()), k=2)
            if u.length+v.length < 220:
                db.join(u, v, rng.choice((-1, 1)))
        # Choose a root from the present state that touches an exposed coordinate.
        target = max(range(n), key=lambda i: unseen[i])
        roots = rng.sample([v for v in db.live.values() if v.children], 5)
        root = max(roots, key=lambda v: Fraction(v.counts(False)[target], v.length))
        absolute = root.counts(False)
        bins = Counter()
        for j in range(root.length):
            i, _ = root.rank(j)
            bins[i] += 1
        assert bins == Counter({i: db.leaves[i].length*k for i, k in absolute.items()})
        db.inject(root, Fraction(rng.choice((-1, 1)), root.length))
        for i, k in bins.items():
            unseen[i] += Fraction(k, root.length)
        hits = {root.rank(rng.randrange(root.length))[0] for _ in range(5)}
        db.reset({i: rng.randint(1, 10) for i in sorted(hits)})
        for i in hits:
            unseen[i] = Fraction(0)
        db.verify()
        for i in range(n):
            drift = db.leaves[i].length*abs(db.exact[i]-db.written[i])
            assert drift <= unseen[i]
            peak = max(peak, unseen[i])
        totals['sampled_versions'] += len(hits)
        totals['steps'] += 1
        totals['ranks_checked'] += root.length
    db.reset({i: 1 for i in range(n)})
    assert len(db.live) == n
    totals['created'] += db.serial
    totals['retired'] += db.retired
    totals['peak_unseen_milli'] = max(totals['peak_unseen_milli'], int(1000*peak))
    assert peak < 5  # small test threshold, exact probability bound is separate


if __name__ == '__main__':
    stress()
    for seed in range(10):
        adaptive(seed)
    for key in sorted(totals):
        print(key, totals[key])
