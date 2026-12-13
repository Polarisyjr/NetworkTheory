"""Two forest layers with M136. A special static table on parallel pairs
gives a deterministic one-sided error for small end-to-end instances."""
from fractions import Fraction
from random import Random
from functools import lru_cache
import sys
from chain_local import Trial
from chain_blocks import BlockChain
from chain_snapshot import Snapshot, width, pieces
from local_rooted import LocalRooted
from test_rows import quotient
from frozen import Frozen, FrozenBlock
from test_diffusion import run
import test_integrated as base


@lru_cache(None)
def certificate(size):
    cuts, steps = run(Random(136), 2, [(0, 1)]*size, 2*size, Fraction(1, 2))
    assert not cuts and steps
    return steps


class StaticPair:
    # 33 double-weight edges per 64. At capacity 32 or below keep all.
    def __init__(self):
        self.i = 0

    def getrandbits(self, k):
        assert k == 1
        bit = self.i >= 33
        self.i = (self.i+1) % 64
        return bit


class PairBlock(FrozenBlock):
    def __init__(self, pairs, d, b, ctx):
        assert len(pairs) == d and len(set(pairs.values())) == 1
        ctx.stats['averages'] += certificate(d)
        super().__init__(pairs, d, b, ctx)
        if self.inv == 2:
            assert len(self.selected) == 33 and d == 64


class Pairs(Frozen):
    block_type = PairBlock


class Stage(Snapshot):
    def __init__(self, V, edges, y, rng, stats, level, coins):
        self.key = str(level)+'_'
        self.active = stats[self.key+'dense'] < 72
        self.pool = {}
        super().__init__(V, edges, y, rng, stats, forest=LocalRooted)

    def sync(self, V, edges, requests, initial=False):
        reply = super().sync(V, edges, requests, initial)
        self.refresh(edges)
        return reply

    def refresh(self, edges):
        real = quotient(edges, self.rep)
        if not self.active:
            self.out = real
            return
        for e, (old, table) in list(self.pool.items()):
            if old == real.get(e):
                continue
            table.sync({})
            assert not table.output()
            for name, z in table.stats.items():
                self.stats[self.key+name] += z
            del self.pool[e]
        sampled = {}
        for e, row in real.items():
            a, b, w = row
            if e not in self.pool:
                assert w % 128 == 0
                atoms = {t: (a, b, w//128) for t in range(128)}
                self.pool[e] = row, Pairs(atoms, 64, 32, Fraction(1, 32), StaticPair())
                self.stats[self.key+'dense'] += 1
            total = sum(x[2] for x in self.pool[e][1].output().values())
            assert 32*total == 33*w
            sampled[e] = a, b, total
        self.out = pieces(sampled, False)


class Solver(Trial):
    layer_type = Stage

    def assert_state(self):
        BlockChain.assert_state(self)
        real = self.edges
        a = b = 1
        for layer in self.layers:
            real = layer.verify(real)
            if layer.active:
                a *= 33
                b *= 32
            if a != b:
                ids = sorted(layer.roots)
                for mask in range(1, 1 << (len(ids)-1)):
                    X = {v for i, v in enumerate(ids) if mask >> i & 1}
                    exact = width(real, X)
                    cost = width(layer.out, X)
                    assert a*exact == b*cost and exact <= cost <= 2*exact
                    self.stats['all_cuts'] += 1

    def move(self, option):
        if option[0] == 2 and all(layer.active for layer in self.layers):
            self.stats['double'] += 1
        super().move(option)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    base.USE_CONES = True
    if sys.argv[1:] == ['--triangle']:
        args = 3, [(0, 1, 4), (1, 2, 2), (0, 2, 1)], 109
        expected = 3, [2, 2, 1], {0, 1}
    else:
        args = 2, [(0, 1, 3)], 111
        expected = 3, [3], {0}
    result, counts = base.solve(*args, Solver)
    assert result == expected
    assert all(counts[k] for k in ('move0', 'move1', 'move2', 'redraw0', 'redraw1',
                                    '0_dense', '1_dense', 'double', 'links', 'overflow'))
