"""M142. Exhaustively test feasibility of a nearly tight edge set for ANY potential."""
from random import Random
from collections import Counter
from tight_tree import prepare, mass


def forest(n, E):
    leader = list(range(n))
    tree, extra = [], []
    for e in E:
        a, b = leader[e[0]], leader[e[1]]
        if a == b:
            extra.append(e)
        else:
            leader = [a if v == b else v for v in leader]
            tree.append(e)
    return tree, extra


def possible(n, E, L):
    # |c - (y[u]-y[v])| <= L iff both directed difference bounds hold.
    y = [0]*n
    for _ in range(n):
        old = y.copy()
        for u, v, c in E:
            y[u] = min(y[u], y[v]+c+L)
            y[v] = min(y[v], y[u]-c+L)
        if y == old:
            assert all(abs(c-y[u]+y[v]) <= L for u, v, c in E)
            return True
    return False


def feasible_masks(n, E, L, a, s):
    for mask in range(1, 1 << len(E)):
        F = [e for i, e in enumerate(E) if mask >> i & 1]
        tree, chords = forest(n, F)
        s['subsets'] += 1
        ok = possible(n, F, L)
        if not chords:
            assert ok
            s['forest'] += 1
        if not ok:
            s['rejected'] += 1
            continue
        if chords:
            s['cyclic'] += 1
        assert a*len(chords) < len(F)
        p = {}
        for root in range(n):
            if root in p:
                continue
            p[root] = 0
            todo = [root]
            for x in todo:
                for u, v, c in tree:
                    if u == x and v not in p:
                        p[v] = p[u]-c
                        todo.append(v)
                    if v == x and u not in p:
                        p[u] = p[v]+c
                        todo.append(u)
        for u, v, c in chords:
            assert abs(c-p[u]+p[v]) <= len(F)*L


a = 4
s = Counter()
for seed in range(4):
    rng = Random(seed)
    _, d, base = prepare(2, [(0, 1, 3)], 0, 1, rng, False)
    m = len(base)
    A = 1+8*m*(len(d)-1)*mass(d)
    R = 1 << (4*m**(32*a+1)-1).bit_length()
    L = R//(4*m**(32*a+1))
    B = 1+R*(len(d)-1)*mass(d)
    E = [(u, v, B*(c//A)+rng.randint(1, R)) for u, v, c in base]
    assert all(c % A == 0 for _, _, c in base)
    feasible_masks(len(d), E, L, a, s)
print('M142', sorted(s.items()))
# An admissible nearly balanced long cycle is possible, even with no short ones.
s = Counter()
E = [(i, i+1, 20) for i in range(5)]+[(0, 5, 105)]
feasible_masks(6, E, 1, a, s)
assert s['cyclic'] == 1
assert not possible(6, E[:-1]+[(0, 5, 107)], 1)
print('length six', sorted(s.items()))
