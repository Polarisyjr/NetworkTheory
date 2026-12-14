"""One batch of sparse representatives, including an extra center and physical cuts."""
from collections import Counter
from itertools import product
from random import Random

import curve_time_steiner as st


def instance(scale):
    # Three 4x4x4 grids joined by long straight corridors.
    st.ends.clear()
    st.weight.clear()
    # Lexicographic coordinates give the same tie break at each subdivision.
    vertices = set()
    chains = {}

    def vertex(x):
        vertices.add(x)
        return x

    def link(x, y):
        a, b = vertex(x), vertex(y)
        path = []
        for j in range(1, scale+1):
            z = vertex(tuple(i + (k-i)*j//scale for i, k in zip(x, y)))
            path.append(len(st.ends))
            st.ends[path[-1]], st.weight[path[-1]] = (a, z), 1
            a = z
        assert a == b
        chains[x, y] = path

    grids = []
    for i in range(3):
        cube = {(128*i+x, y, z) for x, y, z in product(range(4), repeat=3)}
        grids.append(sorted(cube))
        for x in sorted(cube):
            for d in range(3):
                y = tuple(x[k]+(k == d) for k in range(3))
                if y in cube:
                    link(tuple(q*scale for q in x), tuple(q*scale for q in y))
        if i:
            for j in range(128*(i-1)+3, 128*i):
                link((j*scale, 0, 0), ((j+1)*scale, 0, 0))

    def idx(x):
        return vertex(tuple(q*scale for q in x))

    return vertices, [[idx(x) for x in g] for g in grids], [p[scale//2] for p in chains.values()]


def batch(scale):
    vertices, grids, midpoints = instance(scale)
    g = st.adj(vertices, st.ends)
    rng = Random(137)
    counts = Counter()
    for _ in range(12):
        used, load = set(), Counter()
        trees = []
        for cube in grids:
            center, *inputs = rng.sample(cube, rng.randint(5, 11))
            assert center not in inputs
            slots = inputs + [center]
            # Independent heap links, no requirement of consistent shortest paths.
            union = set()
            for j, x in enumerate(slots[1:], 1):
                y = slots[(j-1)//2]
                dist, par = st.search(g, x)
                route = st.walk(par, x, y)
                assert len(route) == dist[y] <= 9*scale
                union.update(route)
                counts['walk_steps'] += len(route)
            touched = set().union(*(st.ends[e] for e in union))
            dist, _ = st.search(g, center)
            assert max(dist[v] for v in touched) <= 2*3*9*scale
            assert all(dist[y] > 2*2*3*9*scale for other in grids
                       if other is not cube for y in other)
            assert used.isdisjoint(touched)
            used.update(touched)
            tree = st.Tree(0, touched, union, set(inputs))
            trees.append((tree, set(inputs)))
            for seq in tree.ids:
                load.update(seq)
            counts['ids'] += len(tree.ids)
            counts['reps'] += len(inputs)
            counts['trees'] += 1
            counts['tree_steps'] += len(tree.edges)
        assert max(load.values()) <= 1 + max(len(a).bit_length() for _, a in trees)
        for _ in range(6):
            hits = Counter(e for tree, _ in trees for seq in tree.ids for e in seq)
            if not hits:
                break
            cut = max(midpoints, key=hits.__getitem__)
            before = sum(len(t.ids) for t, _ in trees)
            assert sum(cut in t.edges for t, _ in trees) == 1
            for t, inputs in trees:
                t.step(cut, inputs)
            assert before - sum(len(t.ids) for t, _ in trees) == hits[cut]
            counts['cuts'] += 1
            counts['withdrawals'] += hits[cut]
    return counts


def stress():
    # K=2, h=1, oracle stretch a=2. Represent a very long unit path and a
    # star of identical leaves by their distances and multiplicities.
    n = 2**256-1
    p = (4*n-1).bit_length()
    b = 2**128
    assert (b-1)**2 <= n < b*b and b & (b-1) == 0
    alpha, radius, s = 8, 2, 128*p**3

    def tier(u):
        t = 8*alpha*u
        d = 16*(s+1)*alpha*t
        return t, d, 2*(p+2)*alpha*d

    t1, d1, l1 = tier(4*alpha*radius)
    u0 = 8*l1
    t0, d0, _ = tier(u0)
    far = 2*d0
    assert 2*(far+b)+10 < n and far > 4*s*alpha*t0
    assert d1 < u0 < d0 and t0 > 2*l1
    # One center at 0, the other b-1 centers at far and its b-2 leaves.
    # Four later terminals on the path first attach by unit chords to 0.
    z = 5*u0//4
    sat = [z+i for i in range(4)]
    assert all(1 <= radius and far-y > alpha*radius for y in sat)
    # Delete all chords. Center search from 0 stops with singleton core,
    # empty shell and no center of the other side within t0.
    assert far > d0 and 2 <= b and b-1 < b
    # In the u0 search, use stretch 1 on the first two estimates
    # (exact distance) and by 2 on the third, which may then report far.
    marked = set(sat)
    for y in (z, z+3):
        assert min(marked)+1 <= 2*(u0+1) and y+1 <= 2*(min(marked)+1)
        marked.remove(y)
    assert 2*(min(marked)+1) > 2*(u0+1)
    assert far-max(sat) > alpha*u0 and 3 < b-1
    # The left-side search finishes first. Both children enter tier 1
    # and may choose the same color. Check just the proposed batch inputs.
    left, right = sorted(set(sat)-marked), sorted(marked)
    assert all(y > u0 for y in right) and all(far-y > u0 for y in left)
    assert left[0] < right[0] < right[1] < left[1]
    assert all(y-x <= d1 for x, y in (left, right))
    for center, pair in ((0, left), (far, right)):
        assert min(abs(center-v) for v in pair) > alpha*d1
        assert min(min(x, far-x) for x in pair) > alpha*radius
    assert d1 < left[0] <= d0
    print('two tiers, four deleted chords, overlapping satellite paths, '
          'both center checks fail after promotion')


if __name__ == '__main__':
    stress()
    results = []
    for h in (1, 4, 16):
        record = batch(h)
        print('subdivision', h, *sorted(record.items()))
        results.append(record)
    for h, result in zip((4, 16), results[1:]):
        for k, v in results[0].items():
            assert result[k] == v*(h if k.endswith('_steps') else 1)
