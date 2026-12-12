"""M107: exact small-graph checker. Per-scale balls, fundamental cuts, integer MWU."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import ceil
from random import Random


def balls(n,E,lens,copy,q=2):
    p = sum(copy)
    low = min(lens)
    levels = []
    for w in lens:
        h = 0
        while low*q**(h+1)<=w:
            h += 1
        levels.append(h)
    H = max(levels)+1
    comp = list(range(n))
    selected = []
    survivors = 0
    for i in range(H+p.bit_length()+1):
        if len(set(comp))==1:
            break
        old = Counter()
        active = []
        for e,(a,b) in enumerate(E):
            if levels[e]<=i and comp[a]!=comp[b]:
                old[levels[e]] += copy[e]
                active.append(e)
        adj = defaultdict(list)
        for e in active:
            a,b = E[e]
            t = old[levels[e]]
            m = copy[e]*((p+t-1)//t)
            adj[comp[a]].append((comp[b],m,e))
            adj[comp[b]].append((comp[a],m,e))
        left = set(comp)
        merged = {}
        while left:
            start = min(left)
            S = {start}
            while True:
                out = {}
                boundary = vol = 0
                for u in S:
                    for v,w,e in adj[u]:
                        if v not in left:
                            continue
                        vol += w
                        if v not in S:
                            out[v] = e
                            boundary += w
                if boundary*4*q*H<=vol:
                    break
                assert out
                selected.extend(out.values())
                S.update(out)
            merged.update(dict.fromkeys(S,start))
            left -= S
        comp = [merged[c] for c in comp]
        new = Counter()
        for e in active:
            a,b = E[e]
            if comp[a]!=comp[b]:
                new[levels[e]] += copy[e]
        assert all(q*k<=old[h] for h,k in new.items())
        survivors += sum(new.values())
    assert len(selected)==len(set(selected))==n-1 and len(set(comp))==1
    return selected,survivors


def run(rng,n,E,c,j,P):
    p = len(E)
    T = ceil(F(P*p,j))
    k = ceil(F(T*(2*p-1).bit_length(),P))
    w = [T]*p
    total = Counter()
    rounds = exceptions = 0
    for _ in range(k):
        W = sum(w)
        h = [F(v)+F(W,p) for v in w]
        lens = [v/u for v,u in zip(h,c)]
        copies = [ceil(p*v/(2*W)) for v in h]
        tree,_ = balls(n,E,lens,copies)
        adj = [[] for _ in range(n)]
        for e in tree:
            a,b = E[e]
            adj[a].append((b,e))
            adj[b].append((a,e))
        stretch = F(0)
        for e,(a,b) in enumerate(E):
            dist = {a:0}
            Q = [a]
            for x in Q:
                for y,f in adj[x]:
                    if y not in dist:
                        dist[y] = dist[x]+lens[f]
                        Q.append(y)
            stretch += dist[b]*c[e]
        z = {}
        for e in tree:
            S = [E[e][0]]
            for a in S:
                S.extend(b for b,f in adj[a] if f!=e and b not in S)
            width = sum(u for (a,b),u in zip(E,c) if (a in S)!=(b in S))
            z[e] = F(width,c[e])
        assert stretch==sum(h[e]*u for e,u in z.items())<=W*P
        assert sum(u>T for u in z.values())<=j
        for e,u in z.items():
            if u>T:
                exceptions += 1
                continue
            total[e] += u
            w[e] += ceil(w[e]*u/T)
        assert sum(w)*T<=W*(T+P+1)
        rounds += 1
    assert max(total.values(),default=0)<=k*(4*P+2)
    return rounds,exceptions


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(107)
    rounds = exc = 0
    for i in range(24):
        n = rng.randrange(4,12)
        E = [(a,rng.randrange(a)) for a in range(1,n)]
        E.extend(rng.sample(range(n),2) for _ in range(n))
        c = [1<<rng.randrange(8) for _ in E]
        a,b = run(rng,n,E,c,len(E)-1 if i%2 else len(E)//3,16)
        rounds += a
        exc += b
    # The first BFS picks a star, each of its two edges pays for 24 parallels.
    E = [(0,1),(0,2)]+[(1,2)]*24
    a,b = run(rng,3,E,[1]*len(E),25,4)
    assert b>0
    rounds += a
    exc += b
    # Separate test for the survival bound on a path.
    path = [(i,i+1) for i in range(512)]
    _,s = balls(513,path,[1]*512,[1]*512)
    assert s
    print('tree-family instances, rounds, exceptions, path survivors',25,rounds,exc,s)
