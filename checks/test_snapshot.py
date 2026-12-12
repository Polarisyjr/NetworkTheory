"""M122. Exact physical lifts versus changing, nonexact capacity tables."""
from collections import Counter
from random import Random
from chain_snapshot import Snapshot, pieces, project, width


def missing():
    # At this level a new point 5 splits from point 0. The new point alone
    # is an isolated root. Without activating 0, the old price is too small.
    edges = {i: (i, i+1, 32 if i == 0 else 1) for i in range(4)}
    tree = [(i, i+1) for i in range(4)]
    old = Snapshot(set(range(5)), edges, [0]*6, None, Counter(), tree)
    assert old.sides[1] == {0, 1}
    post = edges.copy()  # keep the heavier internal edge as a moved endpoint
    post[0] = 5, 1, 32
    post[4] = 0, 5, 1
    before = width(edges, old.sides[1])
    after = width(post, old.sides[1])
    price = 2*old.f.cap[1]
    assert (before, price, after) == (1, 2, 34)
    old.sync(set(range(6)), post, {0, 5})
    assert all(0 not in X for X in old.sides.values())
    old.verify(post)
    print('omitted old root: installed width, price, new width', before, price, after)


def table(real, rng, i):
    # An exact dyadic decomposition of independently inflated aggregate pairs.
    # Simulates fresh table changes at every depth, including unrequested vertices.
    raw = pieces(real, False)
    extra = {(a, b, z, 1): (a, b, w//16)
             for (a, b, z, _), (a, b, w) in raw.items() if rng.randrange(2)}
    assert all(w > 0 for a, b, w in extra.values())
    raw.update(extra)
    return pieces(raw, i % 2 == 1)


def verify_ratio(real, approx, depth):
    def pair(rows):
        w = Counter()
        for x, y, z in rows.values():
            if x != y:
                w[min(x, y), max(x, y)] += z
        return w
    a, b = pair(real), pair(approx)
    assert a.keys() == b.keys()
    assert all(a[e] <= b[e] and 16**depth * b[e] <= 17**depth * a[e] for e in a)


def exercise(seed, counts):
    rng = Random(seed)
    n = 36
    y = [rng.randrange(-200, 201) for _ in range(n)]
    def weight():
        return 1 << rng.randrange(20, 26)
    edges = {i: (i, i+1, weight()) for i in range(n-1)}
    for e in range(n, 3*n):
        a, b = rng.sample(range(n), 2)
        edges[e] = a, b, weight()
    g = [rng.randrange(-50, 50) for _ in range(n)]
    layers = []
    owner = []
    frozen = []
    last = [None]*3
    for time in range(12):
        if time:
            requests = set()
            if time % 3:
                # Observe the displayed graph before deciding the next edit.
                root = max(layers[0].out.values(), key=lambda z: z[2])[0]
                e = rng.choice([e for e, (u, v, _) in edges.items() if root in (u, v)])
                a, b, w = edges[e]
                edges[e] = a, b, weight()
                g[a] += 5
                g[b] -= 5
                requests.update((a, b))
            else:
                counts['pure_table_rounds'] += 1
        lift = {i: i for i in range(n)}
        real, approx = edges, edges
        for d in range(3):
            V = set(lift.values())
            verify_ratio(real, approx, d)
            if time == 0:
                # Any tree works for checking the deterministic width invariant.
                tree = [(j, j+1) for j in range(len(V)-1)]
                L = Snapshot(V, approx, y, rng, counts, tree)
                for z in range(0, len(V), 4):
                    L.f.mark(z)
                L.sync(V, approx, set(), initial=True)
                layers.append(L)
                owner.append(lift.copy())
                frozen.append(edges.copy())
            else:
                L = layers[d]
                old_roots = L.roots.copy()
                forwarded = L.sync(V, approx, requests)
                if not requests:
                    assert not forwarded and old_roots == L.roots
                requests = forwarded
            assert L.expand({r: y[r] for r in L.roots}) == {v: y[v] for v in V}
            real = L.verify(real)
            for e, X in L.sides.items():
                A = {x for x, r in lift.items() if r in X}
                B = {x for x, r in owner[d].items() if r in X}
                assert A == B and width(edges, A) == width(frozen[d], B)
                assert width(edges, A) <= 2*L.f.cap[e]
                counts['frozen_widths'] += 1
            old = lift
            lift = {x: L.rep[v] for x, v in old.items()}
            if time:
                prior, z0 = last[d]
                for x, v in lift.items():
                    if prior[x] != v:
                        assert {prior[x], v} <= requests
            z1 = Counter()
            for x, v in lift.items():
                z1[v] += g[x]
            if time:
                assert all(v in requests or z1[v] == z0[v] for v in z1)
            last[d] = lift, z1
            approx = table(project(approx, L.rep), rng, time)
        verify_ratio(real, approx, 3)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    missing()
    counts = Counter()
    for seed in range(64):
        exercise(seed, counts)
    assert counts['renamed'] and counts['excess']
    print('three-level runs', 64, sorted(counts.items()))
