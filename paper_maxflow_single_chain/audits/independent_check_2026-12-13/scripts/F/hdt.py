# Read-only use of the repo's tour.py: amortisation sanity for the temp delete/reinsert pattern,
# plus independent brute-force check of the marked sweep (probe identity, exact output).
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, '/mnt/raid0/Jirong/icml/NetworkTheory_clean/paper_maxflow_single_chain/checks')
from random import Random
from tour import Connectivity, Tour
from boundary import marked_edges
from blocks import Labels
from collections import Counter

def comps(n, edges):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for u, v in edges:
        par[find(u)] = find(v)
    return [find(i) for i in range(n)]

rng = Random(5)
worst = 0
for trial in range(300):
    n = rng.choice((2, 3, 6, 11, 24, 40))
    dc = Connectivity(n)
    base = Tour(n)                       # forest F (virtual edges)
    forest = {}
    # random forest F
    for i in range(1, n):
        if rng.random() < 0.7:
            u = rng.randrange(i)
            forest[i] = (u, i)
            base.link(i, u, i)
            dc.insert(('basis', i), u, i)
    real = {}
    inserts = len(forest)
    for k in range(rng.randrange(0, 4*n)):
        u, v = rng.sample(range(n), 2)
        real[k] = (u, v)
        dc.insert(('real', k), u, v)
        inserts += 1
    stats = Counter()
    for rounds in range(30):
        # random colours per F component
        labels = Labels(base)
        c = comps(n, forest.values())
        col = {}
        for v in range(n):
            r = base.node[v].root()
            if r not in labels:
                labels[r] = rng.randrange(-3, 4) if rng.random() < 0.8 else 0
            col[v] = labels[r]
        target = {k for k, (u, v) in real.items() if col[u] != col[v]}
        before = stats['probes']
        got = marked_edges(dc, labels, stats) if len(set(labels.values())) > 1 else set()
        if len(set(labels.values())) > 1:
            assert stats['probes']-before == len(labels)+2*len(got)
            inserts += len(got)
        assert got == target, (got, target)
        # random real edit / basis exchange between queries
        if real and rng.random() < 0.5:
            k = rng.choice(list(real)); dc.delete(('real', k)); del real[k]
        if rng.random() < 0.5:
            k = max(real, default=0)+1
            u, v = rng.sample(range(n), 2); real[k] = (u, v); dc.insert(('real', k), u, v); inserts += 1
        if forest and rng.random() < 0.5:
            i = rng.choice(list(forest))
            base.cut(i); dc.delete(('basis', i)); del forest[i]
            c = comps(n, forest.values())
            a = rng.randrange(n)
            others = [x for x in range(n) if c[x] != c[a]]
            b = rng.choice(others)
            forest[i] = (a, b); base.link(i, a, b); dc.insert(('basis', i), a, b); inserts += 1
    lg = n.bit_length()-1
    assert dc.promoted <= inserts*lg, (dc.promoted, inserts, lg)
    if inserts*lg:
        worst = max(worst, dc.promoted/(inserts*lg))
print('sweeps exact, probe identity ok; max promoted/(inserts*log2 n) =', round(worst, 3))
