"""M140. Actual cone/MWU trees on a small fan, then M126 batch activation."""
from cones import cones, loads, parameters
from local_rooted import LocalRooted
from chain_snapshot import width


def build(fan, depth, r, heavy=False):
    nxt = 2
    def group(k):
        nonlocal nxt
        S = set(range(nxt, nxt+k))
        nxt += k
        return S
    levels = [group(r*fan**i) for i in range(depth)]
    dummy = group(r)
    pad = [0]*(depth+1)
    j = [0]*(depth+1)
    for i in reversed(range(depth)):
        j[i] = j[i+1]+1+sum(map(len, levels[i+1:]))+pad[i+1]+r*(heavy or i == 0)
        pad[i] = j[i]+2
    leaves = sorted(group(pad[0]))
    requests = [{1} | set(leaves[:pad[i+1]]) | set().union(*levels[i+1:])
                | (dummy if heavy or i == 0 else set()) for i in range(depth)]
    E = [(0, 1, 2)]+[(0, v, 256 if heavy else 1) for v in sorted(dummy)]
    E += [(1, v, 1) for v in leaves]
    for i, S in enumerate(levels):
        parents = sorted(levels[i-1]) if i else [0]*r
        for k, v in enumerate(sorted(S)):
            E.extend([(1, v, 1), (parents[k//fan], v, 1)])
    return levels, dummy, j, requests, E


def exercise(fan, depth, r, heavy=False):
    levels, dummy, j, requests, E = build(fan, depth, r, heavy)
    initial = dict(enumerate(E))
    demand = width(initial, {0} | (dummy if heavy else set()))
    hit = set()
    rounds = 0
    masks = []
    for i, current in enumerate(levels):
        if heavy:
            assert all((0, v, 256) in E for v in dummy)
            assert all((1, v, 1) in E for v in levels[-1])
            assert width(dict(enumerate(E)), {0}) >= 256*r
            assert width(dict(enumerate(E)), {1}) >= len(levels[-1])
        ids = sorted({v for a, b, _ in E for v in (a, b)})
        index = {v: z for z, v in enumerate(ids)}
        G = [(index[a], index[b], w) for a, b, w in E]
        p, n = len(E), len(ids)
        assert j[i] < p and set.union(*requests[i:]) <= set(ids)
        assert len(requests[i]) > j[i+1]
        assert sum(map(len, requests[i:])) == j[i]
        _, _, P = parameters(n, G)
        T = (P*p+j[i]-1)//j[i]
        h = (2*p-1).bit_length()
        k = 1 << (((T*h+P-1)//P)-1).bit_length()
        w = [T]*p
        for _ in range(k):
            tree, _ = cones(n, G, w)
            cap = loads(n, G, tree)
            pairs = {tuple(sorted(E[e][:2])) for e in tree}
            left = current | (dummy if heavy or i <= 1 else set())
            assert pairs == {(0, 1)} | {(0 if v in left else 1, v) for v in ids[2:]}
            assert 0 in tree
            for e in tree:
                if cap[e] > T*G[e][2]:
                    assert e == 0
                else:
                    den = T*G[e][2]
                    w[e] += (w[e]*cap[e]+den-1)//den
            rounds += 1
        # On this small instance st need not exceed the cutoff.
        f = LocalRooted(n, [G[e][:2] for e in tree], G)
        f.mark(1)
        for x in sorted(requests[i]-{1}):
            f.mark(index[x])
        rep = {v: ids[f.rep[index[v]]] for v in ids}
        assert set(rep.values()) == requests[i] | {0}
        assert all(rep[v] == 0 for v in current)
        if not i:
            side = {0} | current | dummy
            roots = set(rep.values())
            assert min(len(roots & side), len(roots-side)) > r
            masks.append(min(len(roots & side), len(roots-side)))
        assert all(rep[v] == v for R in requests[i+1:] for v in R)
        for e in f.cap.keys()-f.cut:
            a, b = ids[e], ids[f.par[e]]
            assert not {ids[u] for u in f.side(e)} & {0, 1}
            hit.add(tuple(sorted((a, b))))
        E = [(rep[a], rep[b], w) for a, b, w in E if rep[a] != rep[b]]
    assert all((0, v) in hit for v in levels[-1])
    if heavy:
        assert all((0, v, 256) in E for v in dummy)
        E = [e for e in E if e[1] not in dummy]
    assert all(set(e[:2]) == {0, 1} for e in E)
    final = sum(w for a, b, w in E)
    assert final == 2+sum(map(len, levels))
    print('fan, depth, rounds, windows, min roots, widths', fan, depth, rounds,
          j[:-1], masks[0], demand, final)


for args in ((2, 3, 4), (2, 4, 3), (3, 3, 3)):
    exercise(*args)
print("M141 heavy leaves")
for args in ((2, 3, 4), (2, 4, 3), (3, 3, 3)):
    exercise(*args, heavy=True)
