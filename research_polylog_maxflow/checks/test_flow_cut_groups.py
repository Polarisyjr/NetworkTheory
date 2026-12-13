"""Exact regression and pressure tests for the two ranks."""
from fractions import Fraction as Q
from itertools import product
from random import Random

from curve_grid import cube
from deficit import div
from flow_cut_groups import (source, project, average, basis, refine, accept,
                             retract_cut, ranks)
from test_curve_balance_fold import grid


def partitions(m, prefix=(), k=0):
    if not m:
        yield prefix
    else:
        for i in range(k+2):
            yield from partitions(m-1,prefix+(i,),max(k,i))


def verify(n,e,rng,limit=None):
    ids,h = refine(n,e)
    assert accept(n,e,ids)
    if limit is not None:
        assert h[-1]<=limit
    for _ in range(3):
        f = project(n,e,[rng.randrange(-3,4) for _ in e])
        y = average(e,ids,f)
        d = lambda z: div(n,e,[u*x for (_,_,u),x in zip(e,z)])
        assert d(y)==d(f)
    for _ in range(5):
        s = {0}|{i for i in range(2,n) if rng.getrandbits(1)}
        p = retract_cut(n,e,ids,s)
        old = sum(u for a,b,u in e if a in s and b not in s)
        new = sum(u*max(p[a]-p[b],0) for a,b,u in e)
        assert new<=old
        assert min(sum(u for a,b,u in e if p[a]>=t>p[b])
                   for t in set(p) if 0<t<=1)<=new
    return ids,h


def hidden(rng):
    # Two internal fibres, unequal and coprime marginals. Each bundle has
    # its own transportation matrix with the same normalized marginals.
    masses = [[7],[7],[1,2,4],[2,2,3]]
    fibres = [[0],[1],[2,3,4],[5,6,7]]
    base = [(0,2,8),(0,3,6),(2,1,4),(3,1,9),(2,3,3),(3,2,2)]
    labels = list(range(2,8))
    rng.shuffle(labels)
    perm = [0,1]+labels
    edges = []
    for a,b,c in base:
        def ends(i):
            return [perm[v] for v,d in zip(fibres[i],masses[i]) for _ in range(d*c)]
        x,y = ends(a),ends(b)
        rng.shuffle(y)
        for i,j in sorted(set(zip(x,y))):
            edges.append((i,j,sum(v==i and w==j for v,w in zip(x,y))))
    rng.shuffle(edges)
    return edges


def mincut(n,e):
    return min(sum(u for a,b,u in e if mask[a] and not mask[b])
               for x in product(range(2),repeat=n-2) for mask in [(1,0)+x])


def run():
    rng = Random(271)
    count = 0
    for _ in range(20):
        n = 5
        e = [(*rng.sample(range(n),2),rng.randrange(1,12)) for _ in range(5)]
        ids,h = verify(n,e,rng)
        g = project(n,e,source(e))
        for j in partitions(len(e)):
            count += 1
            ok = accept(n,e,j)
            assert ok == (average(e,j,g)==g and all(
                average(e,j,x)==x for z in basis(j) for x in [project(n,e,z)]))
            if ok:
                assert all(average(e,j,z)==z for z in basis(ids))
    print('enumerated graph/partition pairs',count)
    for i in range(5):
        e = hidden(rng)
        ids,h = verify(8,e,rng,6)
        assert mincut(8,e)==7*13
        if not i:
            print('hidden bundles m, probes, ranks, cut',len(e),h,ranks(8,e,ids),mincut(8,e))
    for l in [2,3,4]:
        n,e = grid(l)
        e = [(a,b,2**(j%(l*l))) if j<l**3 else
             (*rng.sample((a,b),2),rng.randrange(1,100)) for j,(a,b,_) in enumerate(e)]
        rng.shuffle(e)
        ids,h = verify(n,e,rng,1)
        assert sum(u*i for i,(_,_,u) in zip(ids,e))==l*(2**(l*l)-1)
        print('wired grid L, m, probes, omitted',l,len(e),h,ids.count(0))
    for l in [3,4,5]:
        n,e = cube(l,42,False)
        ids,h = refine(n,e,cap=3)
        assert ids is None
        print('unit cube L, m, first split',l,len(e),h[0])
    for l in [4,8,16]:
        e = [(2*j,2*j+1,1) for j in range(l)]
        e += [(2*j,2*j+2,1) for j in range(l-1)]
        e += [(2*j+3,2*j+1,1) for j in range(l-1)]
        _,h = refine(2*l,e,cap=3)
        assert h[0]>=l
        print('ladder rungs, m, first split',l,len(e),h[0])


if __name__=='__main__':
    run()
