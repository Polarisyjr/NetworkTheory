"""M152. A single decremental table and a single exact buffer.

Small static partitions reuse rows.partition. Diagnostic assertions can scan
a full block. apply() returns net edits by fresh ID, audit() inspects all IDs.
"""
from collections import Counter
from frozen import Frozen, FrozenBlock
from rows import Undecided


class ObservedBlock(FrozenBlock):
    def retire(self, gone, displaced):
        # A stale sample may have no live owner left. Its serial still matters.
        seen = set()
        for v in gone:
            for i, _, _ in self.prune.inc[v]:
                if i in self.selected and i not in seen:
                    self.ctx.drop((self.serial, i))
                    seen.add(i)
        super().retire(gone, displaced)

    def delete(self, e):
        if self.inv == 1:
            self.ctx.drop((self.serial, self.local[e]))
        return super().delete(e)


class Static(Frozen):
    block_type = ObservedBlock

    def remove(self, e):
        batch = self.loc.pop(e)
        if batch.owner[e] is None:
            self.drop((-1, e))
        moved = batch.delete(e)
        del self.edges[e]
        for x in moved:
            assert self.loc.pop(x) is batch
            del self.edges[x]
        return moved

    def insert(self, e):
        raise AssertionError('decremental table never handles insertions')


class Flat:
    static_type = Static

    def __init__(self, edges, n, B, target, delta, rng):
        assert 0 < B <= n and len(edges) <= n
        self.n, self.B = n, B
        self.limit = B
        self.rng, self.target, self.delta = rng, target, delta
        self.edges = dict(edges)
        self.table = {}
        self.buffer = {}
        self.stats = Counter()
        self.closed = Counter()
        self.generation = -1
        self.gone, self.new = set(), {}
        self.build()
        self.gone, self.new = None, None

    def add(self, key, row):
        assert key not in self.table and key not in self.gone
        self.new[key] = self.table[key] = row
        self.stats['births'] += 1

    def drop(self, key):
        del self.table[key]
        if key in self.new:
            del self.new[key]
        else:
            self.gone.add(key)
        self.stats['withdrawals'] += 1

    def build(self):
        if self.generation >= 0:
            self.closed.update(self.base.stats)
            self.stats['refresh'] += 1
            for key in list(self.table):
                self.drop(key)
        self.generation += 1
        self.buffer.clear()
        self.stats['build_volume'] += self.n
        # Use the full grouping degree, without the earlier capped-port variant.
        ordered = dict(sorted(self.edges.items(), key=lambda kv: kv[1]))
        self.base = self.static_type(ordered, 1 << self.n.bit_length(), self.target,
                           self.delta, self.rng)
        self.base.drop = lambda pair: self.drop((self.generation, 0, pair))
        sample = self.base.output()
        if len(sample) > self.B:
            raise Undecided('static output size')
        for pair, row in sample.items():
            self.add((self.generation, 0, pair), row)

    def apply(self, remove, insert):
        """Disjoint incoming lifetimes. A replacement may reuse the input name."""
        self.gone, self.new = set(), {}
        remove = tuple(remove)
        self.stats['edits'] += len(remove)+len(insert)
        self.stats['arrivals'] += len(insert)
        for e in remove:
            del self.edges[e]
        for e, (u, v, w) in insert.items():
            assert e not in self.edges and u != v and w > 0 and w & (w-1) == 0
            self.edges[e] = (u, v, w)
        assert len(self.edges) <= self.n
        if len(self.buffer)+len(insert) >= self.limit:
            # Skip all work on old blocks. No pruning deletion is issued.
            self.stats['jump'] += 1
            self.build()
        else:
            pending = {}
            for e in remove:
                if e in pending:
                    # Released and then withdrawn in the same external batch.
                    del pending[e]
                    self.stats['cancel'] += 1
                elif e in self.buffer:
                    self.drop(self.buffer.pop(e))
                else:
                    self.stats['static_delete'] += 1
                    moved = self.base.remove(e)
                    self.stats['released'] += len(moved)
                    self.stats['arrivals'] += len(moved)
                    for x in sorted(moved):
                        assert x not in pending
                        pending[x] = None
            if len(self.buffer)+len(insert)+len(pending) >= self.limit:
                self.stats['overflow'] += 1
                self.build()
            else:
                for group in (pending, insert):
                    for e in group:
                        assert e not in self.buffer
                        key = (self.generation, 1, self.stats['births'])
                        self.buffer[e] = key
                        self.add(key, self.edges[e])
        assert len(self.buffer) < self.limit <= self.B and len(self.table) <= 2*self.B
        s = self.stats
        assert self.limit*s['refresh']+len(self.buffer) <= s['arrivals']
        assert s['births'] <= self.B+s['arrivals']+self.B*s['refresh']
        assert s['withdrawals'] <= s['births']
        assert s['build_volume'] == self.n*(1+s['refresh'])
        delta = self.gone, self.new
        self.gone, self.new = None, None
        return delta

    def audit(self):
        # Verify the incremental publication against the original static evaluator.
        assert self.base.edges.keys() == self.base.loc.keys()
        assert self.base.edges.keys().isdisjoint(self.buffer)
        assert self.base.edges.keys() | self.buffer.keys() == self.edges.keys()
        assert all(self.edges[e] == x for e, x in self.base.edges.items())
        expected = {(self.generation, 0, k): v for k, v in self.base.output().items()}
        expected.update({key: self.edges[e] for e, key in self.buffer.items()})
        assert self.table == expected
        assert not self.base.stats['carry']
        assert self.stats['births']-self.stats['withdrawals'] == len(expected)
        return self.closed+self.base.stats
