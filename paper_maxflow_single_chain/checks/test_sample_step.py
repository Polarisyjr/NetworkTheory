"""Controlled M102 steps through both M124 tables and the M117 detector."""
from collections import Counter
from fractions import Fraction
from random import Random
from chain_snapshot import Snapshot, PhysicalChain, width
from chain_blocks import BlockChain
from rows import Rows, Undecided
from test_rows import audit, quotient
import test_integrated as base


class Sampled(Snapshot):
    def __init__(self, V, edges, y, rng, stats):
        self.rng = rng
        # Controlled trees give the dense pair different representatives.
        super().__init__(V, edges, y, rng, stats,
                         [(j, j+1) for j in range(len(V)-1)])

    def sync(self, V, edges, requests, initial=False):
        if initial:
            self.f.mark(0)
            self.f.mark(1)
        out = super().sync(V, edges, requests, initial)
        mapped = quotient(edges, self.rep)
        if initial:
            self.sampler = Rows(mapped, 64, 16, Fraction(1, 2), self.rng)
        else:
            self.sampler.sync(mapped)
        sample = audit(self.sampler)
        self.stats['omitted'] += len(mapped)-len(sample)
        ids = sorted(self.roots)
        for mask in range(1, 1 << (len(ids)-1)):
            X = {v for j, v in enumerate(ids) if mask >> j & 1}
            a, b = width(mapped, X), width(sample, X)
            assert a <= 2*b <= 3*a
            self.stats['local_cuts'] += 1
        # Common factor two, matching the test's local error budget 1/2.
        self.out = {e: (a, b, 2*w) for e, (a, b, w) in sample.items()}
        return out


class Diagnostic(PhysicalChain):
    def install(self, j, snapshot=None):
        assert not j and not self.layers
        V, edges = self.V, self.edges
        for _ in range(base.DEPTH):
            layer = Sampled(V, edges, self.y, self.rng, self.stats)
            self.layers.append(layer)
            V, edges = layer.roots, layer.out
        self.bottom = {v: self.y[v] for v in V}

    def assert_state(self):
        BlockChain.assert_state(self)
        real = self.edges
        for i, layer in enumerate(self.layers):
            real = layer.verify(real)
            ids = sorted(layer.roots)
            for mask in range(1, 1 << (len(ids)-1)):
                X = {v for j, v in enumerate(ids) if mask >> j & 1}
                a, b = width(real, X), width(layer.out, X)
                assert a <= b <= 3**(i+1)*a


def exercise(seed):
    c = [(0, 1, 1)]*512
    c += [(i, i+1, 2) for i in range(1, 6)]
    c += [(i+1, i, 2) for i in range(1, 6)]
    t = Diagnostic([2000, -2000, 0, 0, 0, 0, 0], c, Random(seed), limits=(500, 500))
    T = t.T
    # Position one warm cache just below the refresh threshold.
    h = [T//w for _, _, w in c]
    h[0] = (512*T+512)//513
    assert 64*base.J*(T-h[0]) <= h[0]
    t.init(0, h)
    for _ in range(8):
        options = [o for o in t.query() if o[0] == 2 and o[2] == {0}]
        assert len(options) == 1
        t.move(options[0])
    assert t.edges[0][2] == 2*T and t.stats['omitted']
    stats = Counter(t.stats)
    for i, layer in enumerate(t.layers):
        for k, v in layer.sampler.stats.items():
            stats[str(i)+'_'+k] += v
    return stats


def missing_bridge():
    # A loose row tolerance does not imply a relative cut bound.
    edges = {e: (0, 1, 1) for e in range(128)}
    edges[128] = 1, 2, 1
    mixed = Rows(edges, 64, 16, Fraction(1, 2), Random(0))
    block = mixed.loc[128].owner[128]
    assert block.inv == 2 and not block.bad and block.threshold == 16
    assert width(edges, {2}) == 1 and width(audit(mixed), {2}) == 0
    print('oversized degree tolerance: bridge true 1, sampled 0')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    missing_bridge()
    totals = Counter()
    aborted = []
    for seed in range(8):
        try:
            stats = exercise(seed)
        except Undecided as error:
            assert str(error) == 'repair cap'
            aborted.append(seed)
            continue
        assert stats['0_redraws'] and stats['1_redraws'] and stats['move2'] == 8
        totals.update(stats)
    assert totals['1_reinsert'] and totals['1_carry']
    print('aborted seeds', aborted, 'completed runs', 8-len(aborted), sorted(totals.items()))
