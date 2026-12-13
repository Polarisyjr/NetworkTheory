"""Greedy adversary for the '2 floor(log2 n)+1 root changes' claim (M126 sec.2), single level."""
import random, copy, math, sys
from collections import defaultdict
import sim_levels as S

def make(n, shape, rng):
    # explicit graph = tree edges with random weights + few extra edges; gradient irrelevant
    ed = []
    for v in range(1, n):
        if shape == 'path': p = v - 1
        elif shape == 'rand': p = rng.randrange(v)
        elif shape == 'cat': p = v - 1 if v % 2 else max(0, v - 2)
        elif shape == 'bin': p = (v - 1) // 2
        ed.append((p, v, rng.choice([1, 1, 2, 3, 5, 8])))
    for _ in range(rng.randrange(0, n)):
        ed.append((rng.randrange(n), rng.randrange(n), rng.choice([1, 2, 4])))
    return S.Level(list(range(n)), ed, defaultdict(int), rng, 0)

def blocksize(L, v):
    r = L.rep[v]
    return sum(1 for x in L.tree_verts if L.rep[x] == r)

worst = 0
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 40):
    n = rng.choice([16, 31, 32, 33, 64, 100, 128])
    shape = rng.choice(['path', 'path', 'rand', 'cat', 'bin'])
    L = make(n, shape, rng)
    v = rng.randrange(n)
    lim = 2 * int(math.floor(math.log2(n))) + 1
    hist = [n]
    while True:
        r = L.rep[v]
        cands = [x for x in L.tree_verts if L.rep[x] == r and x not in L.marked]
        best = None
        for x in cands:
            L2 = copy.deepcopy(L)
            L2.request(x)
            if L2.rep[v] != r:
                sz = blocksize(L2, v)
                if best is None or sz > best[0]:
                    best = (sz, x)
        if best is None:
            break
        L.request(best[1])
        hist.append(blocksize(L, v))
    ch = L.nchanges[v]
    assert ch <= lim, (n, shape, ch, lim, hist)
    for j in range(len(hist) - 2):
        assert 2 * hist[j + 2] <= hist[j], hist
    worst = max(worst, ch / lim)
    if trial < 6: print(n, shape, 'changes', ch, 'limit', lim, hist)
print('max ratio changes/limit', worst)
