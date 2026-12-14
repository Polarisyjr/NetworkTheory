"""Exhaust fixed shortest-path witnesses and all simple cycles on small graphs."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from random import Random
from curve_cycle_chain import adjacency, shortest, rev, length, ends, check, gain


def unit(w):
    a = Counter()
    for j in w:
        a[abs(j)] += 1 if j > 0 else -1
    return Counter({i:x for i,x in a.items() if x})


def all_cycles(g):
    adj = adjacency(g, g)

    def visit(root, path, seen, v):
        for j in adj[v]:
            w = ends(g, j)[1]
            if w == root and len(path) > 1 and path[0] > 0:
                yield path+[j]
            elif w > root and w not in seen:
                yield from visit(root, path+[j], seen | {w}, w)
    # Edges are oriented by increasing endpoint. Break reversal by the
    # distinct numbers of the edges at the smallest vertex.
    for r in sorted(adj):
        for c in visit(r, [], {r}, r):
            if abs(c[0]) < abs(c[-1]):
                yield c


def experiment(n, edges, seed):
    rng = Random(seed)
    g = {j:(u,v,rng.choice([1,2,4,8,16])) for j,(u,v) in enumerate(edges,1)}
    adj = adjacency(g, g)
    p = {(u,u):[] for u in range(n)}
    for u,v in combinations(range(n),2):
        p[u,v] = shortest(adj, g, u, v)
        p[v,u] = rev(p[u,v])
    families = []
    for _ in range(10):
        cluster = list(range(n))
        tree = set()
        for j in rng.sample(list(g),len(g)):
            u,v,_ = g[j]
            a,b = cluster[u],cluster[v]
            if a != b:
                tree.add(j)
                cluster = [a if k == b else k for k in cluster]
        adj = adjacency(g, tree)
        fam = {}
        for j,(u,v,l) in g.items():
            if j not in tree:
                fam[j] = [j]+shortest(adj, g, v, u)
        families.append(fam)
    witness = {}
    worst = Fraction(1)
    choices = Counter()

    def store(key,w):
        nonlocal worst
        flow = unit(w)
        best = None
        for t,fam in enumerate(families):
            terms = [(k,flow[k]) for k in fam if flow[k]]
            cost = sum(length(g,fam[k])*abs(x) for k,x in terms)
            if best is None or cost < best[0]:
                best = cost,t,terms
        cost,t,terms = best
        lifted = []
        for k,x in terms:
            c = families[t][k]
            lifted.extend((c if x > 0 else rev(c))*abs(x))
        assert dict(unit(lifted)) == dict(flow)
        true = sum(g[k][2]*abs(x) for k,x in flow.items())
        if true:
            worst = max(worst,Fraction(cost,true))
            choices[t] += 1
        else:
            assert not terms
        witness[key] = lifted

    for u in range(n):
        for v in range(n):
            for w in range(n):
                store((u,v,w),p[u,v]+p[v,w]+p[w,u])
    for j,(u,v,l) in g.items():
        store(j,[j]+p[v,u])

    def expand(w):
        if len(w) == 1:
            j = w[0]
            return witness[j] if j>0 else rev(witness[-j])
        k = len(w)//2
        x = ends(g,w[0])[0]
        y = ends(g,w[k])[0]
        z = ends(g,w[-1])[1]
        return expand(w[:k])+expand(w[k:])+witness[x,y,z]

    cycles = list(all_cycles(g))
    assert len({tuple(sorted(map(abs,c))) for c in cycles}) == len(cycles)
    max_ratio = Fraction(0)
    for c in cycles:
        check(g,c,ends(g,c[0])[0],ends(g,c[0])[0])
        rebuilt = expand(c)
        assert dict(unit(c)) == dict(unit(rebuilt))
        ratio = Fraction(length(g,rebuilt),length(g,c))
        assert 1 <= ratio <= 2*worst*(1+(len(c)-1).bit_length())
        max_ratio = max(ratio,max_ratio)
    test = [w for fam in families for w in fam.values()]
    y = Counter()
    for _ in range(100):
        y[rng.choice(list(g))] += rng.randint(-20,20)
        def opt(terms):
            return max(Fraction(abs(gain(y,c)),length(g,c)) for c in terms)
        assert opt(test) <= opt(cycles) <= max_ratio*opt(test)
    print("vertices",n,"edges",len(g),"witnesses",len(witness),"simple cycles",len(cycles),
          "families used",len(choices),"witness factor",worst,"max cost ratio",max_ratio)


experiment(6,list(combinations(range(6),2)),5)
for dims in [(2,2,2),(2,2,3)]:
    n = dims[0]*dims[1]*dims[2]
    edges = [(i,i+s) for i in range(n) for s,d in zip((1,dims[0],dims[0]*dims[1]),dims)
             if (i//s)%d < d-1]
    experiment(n,edges,100+n)
print("exact reconstructions, costs and 300 gradient checks passed")
