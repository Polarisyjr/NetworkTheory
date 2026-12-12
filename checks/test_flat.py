"""M152-153. Follow actual publication deltas through two snapshots."""
from fractions import Fraction
from random import Random
from flat import Flat
from local_rooted import LocalRooted
from test_frozen import sides, width
from test_rows import quotient


class Stride:
    # Deterministic balanced samples on complete parallel groups.
    def __init__(self):
        self.tick = 0

    def getrandbits(self, n):
        result = self.tick % (1 << n)
        self.tick += 1
        return result


def patch(table, remove, insert):
    old = table.table.copy()
    gone, additions = table.apply(remove, insert)
    assert gone == old.keys()-table.table.keys()
    assert additions.keys() == table.table.keys()-old.keys()
    assert old.keys().isdisjoint(additions)
    for e in gone:
        del old[e]
    old.update(additions)
    assert old == table.table
    table.audit()
    return gone, additions


def selected(t):
    # The adversary sees the public samples and attacks one original block.
    blocks = {batch.owner[i] for i, batch in t.base.loc.items()}
    block = min((b for b in blocks if b is not None and b.inv > 1),
                key=lambda b: b.serial)
    return [block.ids[i] for i in sorted(block.selected) if block.ids[i] in block.local]


def run(incremental=False):
    n = 6
    raw = {e: (0, 1, 1) for e in range(512)}
    raw.update({511+i: (i, i+1, 8) for i in range(1, n-1)})
    upper = Flat(raw, 600, 200, 64, Fraction(1, 32), Stride())
    f = LocalRooted(n, [(i, i+1) for i in range(n-1)], list(upper.table.values()))
    f.mark(1)
    lower = Flat(quotient(upper.table, f.rep), 400, 108, 32, Fraction(1, 32), Stride())
    if incremental:
        from paths import Selector
        from projected import Projection
        sel = Selector([f.par[i] for i in range(n)], f.cap, list(range(n)), 1)
        sel.mark(1)
        projection = Projection(upper.table, sel.rep)
    checks = changes = same = 0
    tree = f.cap.copy()
    for step in range(1, 47):
        before = f.rep.copy()
        picked = selected(upper)
        if step == 12:
            # Real endpoint change. The forest must update its representatives.
            keys, adds = [514], {514: (3, 5, 16)}
        elif step == 24:
            # Large simultaneous input under fresh identities, no old-block debt.
            keys = [e for e, r in raw.items() if r == (0, 1, 1)][:210]
            adds = {e: raw[e] for e in keys}
        else:
            # Choosing two consecutive samples can cancel a release in this batch.
            keys = picked[:2 if step in (9, 21, 33) else 1]
            adds = {e: raw[e] for e in keys}
        req = {v for e in keys for v in raw[e][:2]+adds[e][:2]}
        raw.update(adds)
        moved = []
        for v in sorted(req):
            f.mark(v)
            if incremental:
                moved.extend(sel.mark(v)[0])
                assert all(f.rep[i]==sel.rep[i] for i in range(n))
        gen = upper.generation
        gone, fresh = patch(upper, keys, adds)
        assert upper.edges == raw and f.cap == tree
        if f.rep == before:
            # A whole table may change while no new roots are needed.
            remove = gone & lower.edges.keys()
            insert = quotient(fresh, f.rep)
            same += upper.generation != gen
        else:
            changes += 1
            final = quotient(upper.table, f.rep)
            remove = {e for e, v in lower.edges.items() if final.get(e) != v}
            insert = {e: v for e, v in final.items() if lower.edges.get(e) != v}
        if incremental:
            observed = projection.apply(gone, fresh, moved, sel.rep)
            assert observed == (remove,insert)
            remove,insert = observed
        patch(lower, remove, insert)
        assert lower.edges == quotient(upper.table, f.rep)
        assert all(width(raw.values(), f.side(i)) <= 2*f.cap[i] for i in f.cap.keys()-f.cut)
        for x in sides(n):
            a = width(raw.values(), x)
            b = width(upper.table.values(), x)
            c = width(lower.edges.values(), x)
            d = width(lower.table.values(), x)
            assert 15*a <= 16*b <= 17*a and 15*c <= 16*d <= 17*c
            if x <= f.roots:
                pulled = {v for v in range(n) if f.rep[v] in x}
                real = width(raw.values(), pulled)
                assert 15**2*real <= 16**2*d <= 17**2*real
            checks += 1
    if incremental:
        assert projection.edges == upper.table and projection.out == lower.edges
        print('incremental two-level projection',sorted(projection.stats.items()))
    u, t = upper.stats, lower.stats
    assert same and changes and u['overflow'] and u['jump'] and u['cancel']
    assert upper.audit()['ghost_hits'] and t['jump']
    print('two layers, cuts, representative changes, refreshes with old roots',
          checks, changes, same)
    print('upper and lower builds, releases, cancelled, ghost hits',
          u['refresh'], t['refresh'], u['released'], u['cancel'], upper.audit()['ghost_hits'])


def keep():
    t = Flat({e: (0, 1, 1) for e in range(512)}, 600, 320, 64, Fraction(1, 32), Stride())
    for _ in range(9):
        e = selected(t)[0]
        patch(t, [e], {})
    assert len(t.buffer) == 247 and not t.generation
    pending = list(t.buffer)
    patch(t, pending[:100], {e: (1, 0, 2) for e in pending[:25]})
    assert len(t.buffer) == 172 and t.edges == {**t.base.edges, **{e: t.edges[e] for e in t.buffer}}
    assert width(t.table.values(), {0}) == width(t.edges.values(), {0})
    print('retained exact buffer, then deletion and endpoint replacement', 247, len(t.buffer))


class Walsh:
    # Sign error is a balanced 2-by-2 tensor times the order-16 Walsh matrix.
    def __init__(self):
        self.slot = 0

    def getrandbits(self, n):
        assert n == 1
        a, b = divmod(self.slot, 32)
        self.slot = (self.slot+1) % 1024
        return (a+b+bin((a//2) & (b//2)).count('1')) % 2


def simple():
    raw = {64*i+j: (i, j+64, 1) for i in range(64) for j in range(64)}
    t = Flat(raw, 4608, 2200, 16, Fraction(1, 32), Walsh())
    assert len(t.table) == 2048 and t.audit()['blocks'] == 4
    for block in set(batch.owner[e] for e, batch in t.base.loc.items()):
        assert block.d == 32 and block.prune.b == 16 and not any(block.err.values())
        M = [1 if i in block.selected else -1 for i in range(1024)]
        assert all(sum(M[32*i+j]*M[32*l+j] for j in range(32)) ==
                   (32*(-1)**(i+l) if i//2 == l//2 else 0)
                   for i in range(32) for l in range(32))
    rng = Random(152)
    tests = [{i} for i in range(128)]
    tests += [{i for i in range(128) if rng.getrandbits(1)} for _ in range(128)]
    def verify():
        for X in tests:
            exact = width(raw.values(), X)
            approx = width(t.table.values(), X)
            assert 5*abs(approx-exact) <= 3*exact
    verify()
    for e in (0, 2):
        patch(t, [e], {e: raw[e]})
        verify()
    assert t.stats['released'] == 30 and len(t.buffer) == 32
    assert t.audit()['ghost_hits'] == 1
    # Rebuild the same graph under an entirely fresh input ID space.
    other = {e+len(raw): row for e, row in raw.items()}
    patch(t, raw, other)
    assert t.generation == 1 and not t.buffer and len(t.table) == 2048
    verify()
    print('simple bipartite graph, input, output, checks, releases',
          len(raw), len(t.table), 4*len(tests), t.stats['released'])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
    keep()
    simple()
