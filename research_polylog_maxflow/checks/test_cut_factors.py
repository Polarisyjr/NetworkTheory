"""Independent capacities, terminal cuts, repeated transfers and full solves."""
from collections import Counter
from itertools import product
from random import Random
from cut_factors import Factor,leaf,merge,forget,sums,solve,optimize,recover
from deficit import div
from test_price_guards import build
from tight_tree import verify_transport


def cuts(n,edges,s,t):
    return min(sum(c for u,v,c in edges if mask>>u&1 and not mask>>v&1)
               for mask in range(1<<n) if mask>>s&1 and not mask>>t&1)


def tables(rng,stats):
    for _ in range(140):
        n = rng.randint(3,6)
        k = rng.randint(2,min(n-1,4))
        ports = tuple(range(k))
        edges = [(*rng.sample(range(n),2),rng.randrange(3)) for _ in range(6)]
        f = Factor(ports,[0]*(1<<k),None)
        for i,e in enumerate(edges):
            f = merge(f,leaf(i,e))
        for v in range(k,n):
            f = forget(f,v)
        assert f.ports==ports
        for a,c in enumerate(f.table):
            assert c==min(sum(w for u,v,w in edges if m>>u&1 and not m>>v&1)
                          for m in range(a,1<<n,1<<k))
        attainable = set()
        for x in product(*(range(c+1) for u,v,c in edges)):
            d = div(n,edges,x)
            if not any(d[k:]):
                attainable.add(tuple(d[:k]))
        for b in product(*(range(-f.table[(1<<k)-1-(1<<i)],f.table[1<<i]+1)
                           for i in ports)):
            if sum(b):
                continue
            assert (b in attainable)==all(z<=c for z,c in zip(sums(b),f.table))
            if b in attainable:
                x = recover([f],[list(b)],len(edges))
                assert div(n,edges,x)==list(b)+[0]*(n-k)
                stats['demands'] += 1
        stats['tables'] += 1


def shared(stats):
    # One unit of 0->1 and 2->3 capacity competes for the very same arc.
    edges = [(0,1,2),(2,3,2),(0,4,1),(2,4,1),(4,5,1),(5,1,1),(5,3,1),(1,2,6)]
    f = leaf(0,edges[0])
    for i in range(1,len(edges)-1):
        f = merge(f,leaf(i,edges[i]))
    f = forget(forget(f,4),5)
    assert f.ports==(0,1,2,3)
    # Each exchange has capacity 3, but using both three times is impossible.
    assert f.table[5]==5
    assert all(x<=c for x,c in zip(sums([3,-3,0,0]),f.table))
    assert all(x<=c for x,c in zip(sums([0,0,3,-3]),f.table))
    pieces = [f,leaf(7,edges[7])]
    info = {}
    F,b = optimize(pieces,0,3,32,info)
    x = recover(pieces,b,len(edges))
    assert info['repeated']>0 and F==3==cuts(6,edges,0,3)
    assert verify_transport(6,edges,0,3,[z for a in x for z in (a,0)]+[F])
    # A shortest hop path can visit a table twice along disjoint unit paths.
    g = merge(leaf(0,(0,1,1)),leaf(1,(2,3,1)))
    F,b = optimize([g,leaf(2,(1,2,1))],0,3,4,info)
    assert info['hops']==info['repeated']==F==1
    assert recover([g,leaf(2,(1,2,1))],b,3)==[1,1,1]
    stats['shared'] += 2


def solves(rng,stats):
    for n in range(2,10):
        for i in range(100):
            edges = [(rng.randrange(n),rng.randrange(n),
                      rng.getrandbits(110 if i%8==0 else 3))
                     for _ in range(rng.randrange(4*n))]
            s,t = rng.sample(range(n),2)
            extra = [j for j in range(len(edges)) if not rng.randrange(6)]
            order = rng.sample(range(n),n) if i%2 else None
            info = {}
            F,x,S = solve(n,edges,s,t,width=i%6,extra=extra,order=order,stats=info)
            assert F==cuts(n,edges,s,t)
            stats['cuts'] += 1
            stats['partial'] += int(info['eliminated']<n)
    for n in (12,32,100,400):
        for w in (1,2,3):
            # Banded backbone plus arbitrary additional directed arcs.
            edges = [(i,j,rng.randint(1,100)) for i in range(n)
                     for j in range(i+1,min(n,i+w+1))]
            k = int(n**.5)
            extra = range(len(edges),len(edges)+k)
            edges += [(*rng.sample(range(n),2),rng.randint(1,100)) for _ in extra]
            info = {}
            solve(n,edges,order=range(n),extra=extra,width=w,stats=info)
            assert info['eliminated']==n and info['ports']<=2*w+2
            assert info['pieces']<=k+2*(2*k+2)
            stats['band'] += 1


def crossed():
    report = []
    for k,w in ((4,2),(8,4),(16,3)):
        n,g,_,_,_,_,_,_ = build(k,303,w,True)
        info = {}
        F,x,S = solve(n,g[:-1],stats=info)
        assert F==k*(w+1) and info['eliminated']==n
        report.append((len(g)-1,F,info['width'],info['pieces'],info['rounds']))
    return report


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(306)
    stats = Counter()
    tables(rng,stats)
    shared(stats)
    solves(rng,stats)
    print('cut factors',sorted(stats.items()))
    print('crossed edges, flow, width, pieces, rounds',crossed())
