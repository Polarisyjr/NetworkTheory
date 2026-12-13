"""Independent checks for disjoint cut rows, robust aggregation and reuse."""
import itertools
from random import Random
from fractions import Fraction as R
from collections import Counter

from deficit import div
from layers import (Ellipsoid, fit, independent_layers, inverse,
                    leverage_cut, matvec, sample_limit)
from reference import solve
from reuse import exact, lift
from test_reference import tower, comb


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def layer_checks(rng):
    count = 0
    # Include circulations, parallel arcs, zero capacities, and antiparallel arcs.
    for _ in range(300):
        n = rng.randrange(3,20)
        K = 4096
        table = {}
        for i in range(8):
            path = [0,*rng.sample(range(1,n-1),rng.randrange(1,n-1)),n-1]
            for edge in zip(path,path[1:]):
                table[edge] = table.get(edge,0)+K//4
        arcs = [(a,b,w+rng.randrange(300)) for (a,b),w in table.items()]
        x = list(table.values())
        for _ in range(6):
            a,b = rng.randrange(n),rng.randrange(n)
            u = rng.randrange(100)
            arcs.extend([(a,b,u),(b,a,u)])
            x.extend([u,u])
        h = [rng.randint(0,u//4) for _,_,u in arcs]
        res = solve(n,arcs,0,n-1,K,h,budget=0,witness=x)
        if res.status != 'separator':
            continue
        rows = independent_layers(arcs,K,h,res,n-1)
        used = set()
        for row in rows:
            vertices = {i for i,v in enumerate(res.label) if v in (row.j,row.j+1)}
            assert not vertices & used
            used |= vertices
            # Recompute the imbalance on the two adjacent layers directly.
            value = 0
            for (a,b,_),g,p in zip(arcs,x,h):
                if (res.label[a],res.label[b]) == (row.j,row.j+1):
                    value += g-p
                if (res.label[b],res.label[a]) == (row.j,row.j+1):
                    value -= g-p
            assert value == row.dot(x)-row.dot(h) >= row.margin >= K//2
            count += 1
    assert count > 100
    # A frozen budget h=u has arbitrarily high excess on arcs incident to
    # the same vertex. Counts of vertex-disjoint bad pairs stay small.
    n,edges,K = tower(32)
    q = 2*K//32
    g = [q]*len(edges)
    for i in range(2,n):
        edges.extend([(0,n,q),(n,i,q)])
        g.extend([0,0])
    u = [e[2] for e in edges]
    run = solve(n+1,edges,0,1,K,u,witness=g)
    assert len(run.phases) <= 5
    return count


def test_geometry(rng):
    # Every retained sample lies in the updated rational ellipsoid.
    for p in (2,3,5):
        ell = Ellipsoid(p)
        target = [R(i+1,p*(p+1)) for i in range(p)]
        for _ in range(60):
            normal = [rng.randint(-25,25) for _ in range(p)]
            if not any(normal):
                normal[0] = 1
            gap = [x-y for x,y in zip(target,ell.c)]
            if dot(gap,normal) < 0:
                normal = [-z for z in normal]
            ell.cut(normal)
            dx = [x-y for x,y in zip(target,ell.c)]
            assert dot(dx,matvec(inverse(ell.A),dx)) <= 1
    for p in (1,2,3,5):
        for b in (1,2,3):
            # A very large minority can reverse the sign of the raw sum.
            k = sample_limit(p,b,10**10)
            v = [[10 if i%p==j else 0 for j in range(p)] for i in range(k-b)]
            v += [[-10**9]+[0]*(p-1)]*b
            assert sum(map(sum,v)) < 0
            normal = leverage_cut(v,b)
            assert normal is not None and sum(normal)>0
    # The multi-dimensional solver must actually make cuts before success.
    n,K = 20,1024
    arcs = [(i,i+1,2*K) for i in range(n-1)]
    zero = [0]*len(arcs)
    g = [2*K]*len(arcs)
    trace = []
    status,_ = fit(n,arcs,0,n-1,K,[zero,g,zero,zero,zero,zero],0,trace=trace,witness=g)
    assert status == 'flow' and any(row['status']=='separator' for row in trace)
    # A single arbitrary bad edge, and many parallel arcs in the same row.
    n,K = 35,8192
    edges = [(i,i+1,2*K) for i in range(n-1)] + [(5,6,2*K)]*64
    flow = [2*K]*(n-1)+[0]*64
    templates = [[0]*(n-1)+[2*K]*64,[2*K]*(n-1)+[0]*64]
    assert fit(n,edges,0,n-1,K,templates,1,witness=flow)[0] == 'flow'


def check_lift(rng):
    for _ in range(100):
        arcs = [(rng.randrange(6),rng.randrange(6),rng.randrange(50)) for _ in range(30)]
        f,g,h = [[rng.randint(0,u) for _,_,u in arcs] for _ in range(3)]
        scale = 256
        _,(a,b) = lift(arcs,f,[g,h],scale)
        for i in range(len(arcs)):
            assert (a[2*i]-a[2*i+1])-(b[2*i]-b[2*i+1]) == scale*(g[i]-h[i])
    # Clipping at a guessed residual value destroys the identity.
    assert min(9,2)-min(8,2) != 9-8


def check_exact(rng):
    stats = Counter()
    for trial in range(120):
        n = rng.randrange(2,8)
        arcs = [(rng.randrange(n),rng.randrange(n),rng.randrange(25))
                for _ in range(rng.randrange(24))]
        source,sink = rng.sample(range(n),2)
        expected = min(sum(u for a,b,u in arcs if cut[a] and not cut[b])
            for cut in itertools.product([False,True],repeat=n)
            if cut[source] and not cut[sink])
        budgets = [[rng.randint(0,u) for _,_,u in arcs] for _ in range(1+trial%2)]
        trace = []
        v,x,side = exact(n,arcs,source,sink,budgets,trace=trace)
        assert expected == v == sum(u for a,b,u in arcs if a in side and b not in side)
        assert div(n,arcs,x)==[v*((i==source)-(i==sink)) for i in range(n)]
        stats.update(row['status'] for row in trace if 'status' in row)
    for make in [tower,comb]:
        n,arcs,K = make(4)[:3]
        v,_,_ = exact(n,arcs,0,1)
        assert v == 2*K
    # Deliberately uninformative all-zero predictor forces budget increase.
    arcs = [(i,i+1,8) for i in range(15)]
    trace = []
    assert exact(16,arcs,0,15,[[0]*15],trace=trace)[0] == 8
    assert max(r.get('budget',0) for r in trace) > 0
    return stats


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(535455)
    print('independent layer rows:',layer_checks(rng))
    test_geometry(rng)
    check_lift(rng)
    print('OK: 180 ellipsoid inclusions, 12 adversarial aggregates, 100 residual lifts')
    print('120 enumerated cuts + tower/comb/retry:',check_exact(rng))
