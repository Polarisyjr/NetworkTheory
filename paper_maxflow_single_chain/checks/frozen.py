"""M136. Static samples with vertex retirement. Small graph reference.
The sample of a deleted edge remains until a vertex retires or the batch dies.
"""
from collections import Counter
from rows import Rows, Undecided
from unit_prune import Prune


class FrozenBlock:
    pruner = Prune

    def rate(self, pairs, d, ctx):
        return max(1,d//ctx.target)

    def choose(self, i):
        return self.inv == 1 or self.ctx.rng.getrandbits(self.inv.bit_length()-1) == 0

    def __init__(self, pairs, d, b, ctx):
        self.ctx = ctx
        self.d = d
        self.ids = list(pairs)
        self.unit = ctx.edges[self.ids[0]][2]
        self.names = sorted({v for pair in pairs.values() for v in pair})
        idx = {v: i for i, v in enumerate(self.names)}
        self.local = {e: i for i, e in enumerate(self.ids)}
        E = [(idx[u], idx[v]) for u, v in pairs.values()]
        self.prune = self.pruner([2*d]*len(idx), E, b)
        self.inv = self.rate(pairs,d,ctx)
        self.selected = set()
        self.err = Counter()
        self.deleted = Counter()
        self.order = []
        self.threshold = ctx.delta*d
        self.bad = set()
        self.reason = {}
        self.external = 0
        self.serial = ctx.stats['blocks']
        ctx.stats['blocks'] += 1
        for i, (a, c) in enumerate(E):
            chosen = self.choose(i)
            if chosen:
                self.selected.add(i)
            self.err[a] += self.inv*chosen-1
            self.err[c] += self.inv*chosen-1
        self.initial = frozenset(self.selected)
        if any(abs(x)>self.threshold for x in self.err.values()):
            raise Undecided('static degree test')
        assert all(len(row) <= d for row in self.prune.inc)

    def check(self, v):
        if self.deleted[v] > self.threshold or abs(self.err[v]) > self.threshold:
            self.bad.add(v)
        else:
            self.bad.discard(v)

    def retire(self, gone, displaced):
        p = self.prune
        for u in gone:
            self.order.append(u)
            self.bad.discard(u)
            for i, v, _ in p.inc[u]:
                if v in p.live:
                    self.err[v] -= self.inv*(i in self.initial)-1
                    self.check(v)
                self.selected.discard(i)
                e = self.ids[i]
                if e in self.local:
                    displaced.add(e)
                    del self.local[e]

    def delete(self, e):
        p = self.prune
        i = self.local.pop(e)
        self.external += 1
        if self.inv == 1:
            self.selected.remove(i)
            return set()
        self.ctx.stats['deleted_samples'] += int(i in self.selected)
        for v in p.a[i]:
            self.deleted[v] += 1
            self.check(v)
        displaced = set()
        self.retire(p.delete(i), displaced)
        while self.bad:
            v = min(self.bad)
            assert v in p.live
            why = 'budget' if self.deleted[v] > self.threshold else 'error'
            self.reason[v] = why
            self.ctx.stats[why] += 1
            gone = []
            for j, _, _ in p.inc[v]:
                if j in p.arcs:
                    gone.extend(p.delete(j))
            assert v in gone
            gone.remove(v)
            self.retire([v]+gone, displaced)
        self.ctx.stats['ghost_hits'] += int(i in self.selected)
        assert set(self.local.values()) == p.arcs
        return displaced

    def audit(self):
        if self.inv == 1:
            assert self.selected == set(self.local.values())
            return
        p = self.prune
        p.audit()
        assert self.selected == {i for i in self.initial if set(p.a[i]) <= p.live}
        assert p.deleted <= self.external+self.d*len(self.reason)
        assert self.ctx.delta*self.d*len(self.order) <= 8*p.b*self.external
        for v in p.live:
            val = sum(self.inv*(i in self.initial)-1 for i, u, _ in p.inc[v] if u in p.live)
            assert val == self.err[v] and abs(val) <= self.threshold
            assert self.deleted[v] <= self.threshold
        prev = set()
        for v in self.order:
            if self.reason.get(v) == 'error':
                val = sum(self.inv*(i in self.initial)-1 for i, u, _ in p.inc[v] if u not in prev)
                assert abs(val) > self.threshold
            prev.add(v)
        assert len(prev) == len(self.order) == len(p.g)-len(p.live)

    def output(self):
        for i in self.selected:
            a, b = self.prune.a[i]
            yield (self.serial, i), (self.names[a][0], self.names[b][0], self.unit*self.inv)


class Frozen(Rows):
    block_type = FrozenBlock

    def output(self):
        result = {}
        for batch in self.bins.values():
            blocks = set()
            for e, block in batch.owner.items():
                if block is None:
                    result[-1, e] = self.edges[e]
                else:
                    blocks.add(block)
            for block in blocks:
                block.audit()
                result.update(block.output())
        return result
