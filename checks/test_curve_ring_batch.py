"""Exhaust small ring edits, connected gains and compressed-port expansions."""
from itertools import product,combinations
from random import Random
from curve_ring_batch import (ports,physical,split,endpoints,batch,rewire,trace,refine)


def check(length,pairs,cycles,limit):
    used = set()
    for c in cycles:
        assert 0<len(c)<=limit and any(e<0 for e,s in c)
        seen = set()
        for i,(e,s) in enumerate(c):
            a,b = endpoints(length,pairs,e,s)
            u,t = c[i-1]
            assert s in (-1,1) and e not in used and a not in seen
            assert a==endpoints(length,pairs,u,t)[1]
            used.add(e)
            seen.add(a)
    return len(used)


def matchings(v):
    if not v:
        yield []
    else:
        for j in range(1,len(v)):
            for tail in matchings(v[1:j]+v[j+1:]):
                yield [(v[0],v[j])]+tail


def contact():
    trials = gains = 0
    for l,k in ((4,2),(3,2),(2,4)):
        for ch in matchings(list(range(l*k))):
            for opt in product(range(3),repeat=len(ch)):
                groups = [{i} for i in range(k)]
                tree = [0]*len(ch)
                for j,((x,y),t) in enumerate(zip(ch,opt)):
                    a,b = groups[x//l],groups[y//l]
                    if t and a!=b:
                        new = a|b
                        for u in new:
                            groups[u] = new
                        tree[j] = t
                if len(groups[0])!=k:
                    continue
                trials += 1
                base = trace(k,l,ch,tree)
                assert len(base)==1
                tour = trace(k,l,ch,opt)
                if len(tour)>k:
                    assert sum(t!=0 for t in opt)>=2*k-1
                    gains += 1
                # Contract tree contacts to one ring, reversing local port
                # signs when the two traversals have opposite orientations.
                from curve_chord_switch import circuits
                at = {}
                for pos,(e,s) in enumerate(base[0]):
                    v = e if s==1 else e-e%l+(e+1)%l
                    at.setdefault(v,[]).append((pos,s))
                mate = list(range(k*l))
                choices = {i:0 for i in mate}
                for (x,y),t,b in zip(ch,opt,tree):
                    if not t or b:
                        continue
                    (u,p), = at[x]
                    (v,q), = at[y]
                    mate[u],mate[v] = v,u
                    choices[min(u,v)] = t if p==q else 3-t
                assert len(circuits(mate,choices))==len(tour)
    print('connected, gains and tree contractions',trials,gains)


def certificate_count():
    # Two triangles. Enumerate every simple cycle using any of the four
    # supplied edges, then every disjoint triple that connects both rings.
    total = successful = 0
    l = 3
    universe = list(combinations(range(6),2))+[(v,v) for v in range(6)]
    for ids in combinations(range(len(universe)),4):
        pairs = [universe[i] for i in ids]
        if all(x//l==y//l for x,y in pairs):
            continue
        edges = [(e,endpoints(l,pairs,e,1)) for e in range(-4,6)]
        adj = [[] for _ in range(6)]
        for e,(x,y) in edges:
            adj[x].append((e,y))
            adj[y].append((e,x))
        masks = set()
        def dfs(x,taken,seen):
            for e,y in adj[x]:
                b = 1<<(e+4)
                if b&taken:
                    continue
                if y==start and (taken|b)&15:
                    masks.add(taken|b)
                elif y>start and y not in seen:
                    dfs(y,taken|b,seen|{y})
        for start in range(6):
            dfs(start,0,{start})
        for a,b,c in combinations(masks,3):
            if (a&b)|(a&c)|(b&c):
                continue
            total += 1
            chosen = (a|b|c)&15
            if any(chosen>>(3-i)&1 and x//l!=y//l for i,(x,y) in enumerate(pairs)):
                assert chosen==15
                successful += 1
    print('disjoint triples and connected triples',total,successful)


def examples():
    rng = Random(92)
    for k,l,width in ((16,512,4),(48,512,12),(65,256,15)):
        n = k*l
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n)]
        out,counts = batch(k,l,pairs,width,64)
        used = check(l,pairs,out,l//2)
        assert all(size>=width and count>=2*size for size,m,count in counts)
        z = list(range(n))
        rng.shuffle(z)
        ch = [(x,y) for x,y in zip(z[::2],z[1::2]) if max(x,y)<width*l]
        opt = rewire(l,ch,12*width)
        cycles = trace(k,l,ch,opt)
        assert len(cycles)>k
        assert sorted(e for c in cycles for e,s in c)==list(range(n))
        print('rings length width outputs coverage switch gain',k,l,width,len(out),used,len(cycles)-k)
    pairs = [(0,0)]*20+[(3,3),(0,3)]*14+[(1,2)]*30
    assert any(d==0 for i,j,g,x,d in ports(3,pairs))
    trails = list(physical(3,pairs,25))
    out = [c for walk in trails for c in split(3,pairs,walk) if any(e<0 for e,s in c)]
    assert out
    print('collision cycles, coverage',len(out),check(3,pairs,out,1000))


def corridor():
    from curve_corridor import pack
    n = 8300
    rng = Random(n)
    pairs = [(rng.randrange(n),rng.randrange(n))
             for _ in range(n*(n+1).bit_length()**2)]
    old = pack(n,pairs,{},(2,2,1,4),2,limit=131072,budget=1000000,batches=1)
    fresh = len(pairs)
    pairs.extend((rng.randrange(n),rng.randrange(n)) for _ in range(n*25))
    out = refine(pairs,old,fresh,len(old),25)
    used = set()
    for c in out:
        assert len(c)<=min(map(len,old))//2 and any(j>=fresh for j,s in c)
        for i,(j,s) in enumerate(c):
            x = pairs[j][s<0]
            e,t = c[i-1]
            assert x not in used and pairs[e][t>0]==x
            used.add(x)
    print('corridor lengths, replacement count, covered vertices',list(map(len,old)),len(out),len(used))
    assert len(out)>len(old)


if __name__=='__main__':
    contact()
    certificate_count()
    examples()
    corridor()
