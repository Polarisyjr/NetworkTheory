"""Capped two-table refreshes, with a third layer of true cut checks."""
from collections import Counter
from fractions import Fraction
from random import Random
from rows import Rows, Undecided
from chain_snapshot import width, project


def audit(r):
    active = [e for batch in r.bins.values() for e in batch.owner]
    assert len(active) == len(r.edges) and set(active) == r.edges.keys() == r.loc.keys()
    for batch in r.bins.values():
        assert all(r.loc[e] is batch for e in batch.owner)
        for block in set(batch.owner.values())-{None}:
            block.prune.audit()
            assert set(block.local) == {e for e, b in batch.owner.items() if b is block}
            assert block.selected <= block.local.keys()
            assert not block.bad
            for v, row in block.rows.items():
                assert len(row) <= r.cap
                assert row == {e for e in block.local if v in block.pairs[e]}
                err = block.inv*len(block.selected & row)-len(row)
                assert block.error[v] == err and abs(err) <= block.threshold
    return r.output()


def quotient(edges, rep):
    return {e: (a, b, w) for e, (a, b, w) in project(edges, rep).items() if a != b}


def exercise(seed, guarded):
    rng = Random(seed)
    live = {i: (0, 1, 2) for i in range(256)}
    live.update({i+256: (2, 3, 2) for i in range(256)})
    live.update({512: (1, 2, 4), 513: (3, 4, 4), 514: (4, 0, 1)})
    delta = Fraction(1, 2) if guarded else Fraction(1, 4)
    a = Rows(live, 64, 16, delta, rng, guarded)
    rep = dict(enumerate([0, 1, 0, 1, 1]))
    b = Rows(quotient(a.output(), rep), 64, 16, delta, rng, guarded)
    largest = Fraction(0)
    edits = checks = 0
    old = {}
    for t in range(81):
        if t:
            # Read the sample before selecting a deletion or a weight edit.
            out = a.output()
            e = rng.choice(sorted(i for i in out if i < 512))
            if t % 9 == 0:
                u, v, w = live[e]
                live[e] = u, v, 4 if w != 4 else 2
            else:
                del live[e]
            if t == 33:
                rep[2] = 2
            if t == 53:
                rep[4] = 4
            a.sync(live)
        mid = audit(a)
        b.sync(quotient(mid, rep))
        end = audit(b)
        edits += sum(old.get(e) != end.get(e) for e in old.keys() | end.keys())
        old = end
        for exact, approx, vertices in ((live, mid, range(5)),
                                        (quotient(mid, rep), end, sorted(set(rep.values()))),
                                        (quotient(live, rep), end, sorted(set(rep.values())))):
            for mask in range(1, 1 << (len(vertices)-1)):
                X = {v for i, v in enumerate(vertices) if mask >> i & 1}
                u, v = width(exact, X), width(approx, X)
                assert u > 0 and v > 0
                largest = max(largest, Fraction(abs(u-v), u))
                checks += 1
    stats = a.stats+b.stats
    stats['checks'] = checks
    stats['output_changes'] = edits
    assert stats['redraws'] and stats['capped'] and stats['reinsert'] and stats['carry']
    return stats, largest


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    for guarded in (False, True):
        totals = Counter()
        worst = Fraction(0)
        passed = 0
        for seed in range(6):
            try:
                stats, err = exercise(seed, guarded)
            except Undecided:
                if not guarded:
                    raise
                totals['aborted'] += 1
                continue
            passed += 1
            totals.update(stats)
            worst = max(worst, err)
        assert passed
        print('guard, completed, maximum observed relative error, totals',
              guarded, passed, round(float(worst), 4), sorted(totals.items()))
