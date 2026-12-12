"""M116. Sharp star example, and overlap bound for nonuniform children."""
from collections import Counter
from itertools import combinations
from random import Random


def pair(i,j):
    return (i,j) if i<j else (j,i)


def star(g,center):
    out = Counter()
    for (u,v),w in g.items():
        for a in (u,v):
            if a!=center:
                out[pair(a,center)] += w
    return out


def play(k,L,spread):
    t = 8*k
    g = Counter({(0,i):1 for i in range(1,k)})
    original = g.copy()
    for _ in range(L):
        merged,base = Counter(),Counter()
        for j in range(t):
            shift = j%k if spread else 0
            for graph,acc in ((g,merged),(original,base)):
                for (a,b),w in graph.items():
                    acc[pair((a+shift)%k,(b+shift)%k)] += w
        original = base
        g = star(merged,0)
        direct = sum(merged[e] for e in g)
        assert sum(g.values())+direct==2*sum(merged.values())
        if spread:
            assert len(set(merged.values()))==1 and len(merged)==k*(k-1)//2
    if spread:
        assert sum(g.values())*k**L==sum(original.values())*(2*(k-1))**L
    else:
        assert g==original
    return sum(g.values()),sum(original.values())


def mix(rng,k):
    s,t = k,8*k
    N = k*(k-1)//2
    pairs = list(combinations(range(k),2))
    # The same per-child budget, with arbitrary skew and changing supports.
    M = 512
    g = Counter()
    for i in range(t):
        child = Counter()
        for _ in range(1<<(i%8)):
            child[rng.choice(pairs)] += M>>(i%8)
        perm = list(range(k))
        rng.shuffle(perm)
        for (x,y),w in child.items():
            g[pair(perm[x],perm[y])] += w
    H = sum(sorted(g.values(),reverse=True)[:s])
    Q = sum(w*w for w in g.values())
    assert H**2<=s*Q and 2*H<=t*M
    return N*Q<=N*t*M*M+(t*M)**2


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(116)
    assert all(mix(rng,32) for _ in range(24))
    print('24 nonuniform merges, spread and aligned totals',play(32,6,True),play(32,6,False))
