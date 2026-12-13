"""Zero-start M126 + M124 diagnostic. Parallel atoms enable sampling on tiny graphs."""
from fractions import Fraction
from random import Random
import sys
import test_integrated as base
from chain_blocks import BlockChain
from chain_snapshot import Snapshot, PhysicalChain, width
from local_rooted import LocalRooted
from rows import Rows
from test_rows import audit, quotient


class Live(Snapshot):
    def __init__(self, V, edges, y, rng, stats, level, coins):
        self.prefix = str(level)+'_'
        self.coins = coins
        # Each sampled installation keeps one precision until its destruction.
        self.active = stats[self.prefix+'redraws'] < 24 and stats[self.prefix+'dense'] < 150
        self.pool = {}
        super().__init__(V, edges, y, rng, stats, forest=LocalRooted)

    def sync(self, V, edges, requests, initial=False):
        old = self.rep
        before = self.roots
        reply = super().sync(V, edges, requests, initial)
        if not initial:
            fresh = V-old.keys()
            prev = requests-fresh
            assert reply & before == {old[x] for x in prev}
            assert len(reply-before) <= len(fresh)+4*len(prev)
        true = quotient(edges, self.rep)
        if not self.active:
            # One direct singleton batch per identity.
            self.out = true
            return reply
        raw = {}
        for e in sorted(self.pool.keys() | true.keys()):
            row = true.get(e)
            if e in self.pool and self.pool[e][0] == row:
                raw[e] = self.pool[e][2]
                continue
            atoms = {}
            if row:
                a, b, w = row
                assert w % 128 == 0
                atoms = {j: (a, b, w//128) for j in range(128)}
            if e not in self.pool:
                table = Rows(atoms, 64, 32, Fraction(1, 2), self.coins)
            else:
                table = self.pool.pop(e)[1]
                table.sync(atoms)
            for k, z in table.stats.items():
                self.stats[self.prefix+k] += z
            table.stats.clear()
            sample = audit(table)
            if not row:
                assert not sample
                continue
            self.stats[self.prefix+'dense'] += 1
            self.stats[self.prefix+'omitted'] += len(atoms)-len(sample)
            total = sum(x[2] for x in sample.values())
            assert w <= 2*total <= 3*w
            self.stats[self.prefix+'inexact'] += total != w
            raw[e] = a, b, 2*total
            self.pool[e] = row, table, raw[e]
        # Recombine the same endpoints into powers of two for M113.
        self.out = {}
        for e, (a, b, w) in sorted(raw.items()):
            while w:
                z = w & -w
                self.out[e, z] = a, b, z
                w -= z
        return reply


class Trial(PhysicalChain):
    layer_type = Live

    def __init__(self, *args):
        self.coins = Random(124)
        super().__init__(*args)

    def install(self, j, snapshot=None):
        if snapshot is None:
            snapshot = self.read() if self.layers else self.y.copy()
        assert snapshot == self.y
        self.layers = self.layers[:j]
        for i in range(j, base.DEPTH):
            V, edges = (self.layers[-1].roots, self.layers[-1].out) if i else (self.V, self.edges)
            self.layers.append(self.layer_type(V, edges, snapshot, self.rng, self.stats, i, self.coins))
        self.bottom = {v: snapshot[v] for v in self.layers[-1].roots}

    def assert_state(self):
        BlockChain.assert_state(self)
        real = self.edges
        factor = 1
        for layer in self.layers:
            real = layer.verify(real)
            if layer.active:
                factor *= 3
            if factor == 1:
                assert layer.out == {e: row for e, row in real.items() if row[0] != row[1]}
            else:
                ids = sorted(layer.roots)
                for mask in range(1, 1 << (len(ids)-1)):
                    X = {v for j, v in enumerate(ids) if mask >> j & 1}
                    w = width(real, X)
                    assert w <= width(layer.out, X) <= factor*w
                    self.stats['sample_checks'] += 1

    def move(self, option):
        if any(L.active and L.pool for L in self.layers[:option[0]]):
            self.stats['sample_moves'] += 1
        super().move(option)


class PrefixDone(Exception):
    pass


class Prefix(Trial):
    def init(self, k, initial=None):
        if self.stats['samples'] >= 300:
            assert self.stats['sample_moves'] == 10
            print('next stage, sampled moves, redraws', k, self.stats['sample_moves'],
                  self.stats['0_redraws'], self.stats['1_redraws'])
            raise PrefixDone
        super().init(k, initial)

    def move(self, option):
        if any(L.active and L.pool for L in self.layers[:option[0]]):
            assert option[0] == base.DEPTH
            side = option[2]
            for L in reversed(self.layers):
                side = {v for v, r in L.rep.items() if r in side}
            ratio = Fraction(option[3], width(self.edges, side))
            assert 1 < ratio <= 9
            print('terminal price / true width', ratio)
        super().move(option)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    base.USE_CONES = True
    if sys.argv[1:] == ['--prefix']:
        try:
            base.solve(2, [(0, 1, 3)], 111, Prefix)
        except PrefixDone:
            sys.exit(0)
        raise AssertionError('Missing prefix boundary')
    result, counts = base.solve(2, [(0, 1, 3)], 111, Trial)
    assert result == (3, [3], {0})
    assert all(counts[k] for k in ('move0', 'move1', 'move2', 'redraw0', 'redraw1',
                                    'sample_moves', '0_redraws', '1_redraws', '0_inexact',
                                    '1_inexact', 'weight', 'links', 'overflow', 'renamed'))
