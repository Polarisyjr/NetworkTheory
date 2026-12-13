"""Run the M136 small-chain solver with first-cut records and packed marks."""
from ast import literal_eval
from pathlib import Path
import sys
from boundary import Boundary
from chain_blocks import BlockClock
from chain_frozen import Solver, base


class SparseClock(BlockClock):
    detector = Boundary


class SparseChain(Solver):
    clock_type = SparseClock


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    base.USE_CONES = True
    if sys.argv[1:] == ['--triangle']:
        args = 3, [(0, 1, 4), (1, 2, 2), (0, 2, 1)], 109
        expected = 3, [2, 2, 1], {0, 1}
        name = 'triangle'
    else:
        assert not sys.argv[1:]
        args = 2, [(0, 1, 3)], 111
        expected = 3, [3], {0}
        name = 'single'
    result, stats = base.solve(*args, SparseChain)
    assert result == expected
    assert stats['probes'] == stats['marks']+2*stats['reported']
    assert stats['blocks']+stats['boundary'] == stats['pieces']
    path = Path(__file__).resolve().parents[1]/'evidence'/('frozen_'+name+'.txt')
    old = dict(literal_eval('['+path.read_text().split(') [', 1)[1]))
    del old['events']
    new = {k: v for k, v in stats.items() if k not in ('marks', 'probes', 'boundary')}
    assert old == new, (old.items() ^ new.items())
    print('all shared counters match', len(old))
