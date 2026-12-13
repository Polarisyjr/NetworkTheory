"""Exact factorization and individual random columns on wired 3D boxes."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random
from curve_boxes import Grid,vertex,unit,add,clean
from curve_slices import Axis,intervals


def choose(atoms,rng):
    # Deterministic stress cases from the support. No probability claim.
    return rng.choice([a for a in atoms if a[0]])


def sample(state,p,q,rng):
    out = []
    for i,k in enumerate(state):
        x,y = p[i],q[i]
        if x==y:
            z = choose([(row[x],j) for j,row in enumerate(k.P)],rng)[1]
            out.append((z,z))
        else:
            _,u,v = choose(k.couplings[min(x,y)],rng)
            out.append((u,v) if x<y else (v,u))
    return list(map(list,zip(*out)))


def run(L):
    rng = Random(281)
    grid = Grid(L,31,missing_edges=False)
    m = grid.ret
    ax = [Axis([1<<(8*(i==0 or i==L-1)) for i in range(L)],True),
          Axis([1<<i for i in range(L-1)],False),
          Axis([1<<(L-i) for i in range(L-1)],False)]
    pset = list(product(*[a.live for a in ax]))
    edge = grid.edges
    dims = [next(i for i in range(3) if p[i]!=q[i]) for p,q in edge[:m]]
    idx = [{v:j for j,v in enumerate(a.live)} for a in ax]
    zero = [a.kernel(0) for a in ax]
    cur = zero[:]
    updates = []
    for b in (1,2,8,1024,None):
        next_state = [a.kernel(b) if b is not None or i==0 else k
                      for i,(a,k) in enumerate(zip(ax,cur))]
        for j in (range(3) if b is not None else [0]):
            old,new = cur[j],next_state[j]
            updates.append((j,old,new,cur[:]))
            cur[j] = new
    # For each input vertex, each row of Q0 is a sum of products.
    # Compute twice, by signed level sets and by first moments of path samples.
    route = [defaultdict(F) for _ in range(m)]
    tensors = cuts = 0
    for j,old,new,state in updates:
        for f,axis in enumerate(dims):
            if axis!=j:
                continue
            p,q = edge[f]
            x = min(p,q)
            sign = 1 if p<q else -1
            for factor,k in ((1,new),(-1,old)):
                arrays = [h.S[idx[i][x[i]]] if i!=j else k.R[x[i]] for i,h in enumerate(state)]
                tensors += 1
                for rect in product(*map(intervals,arrays)):
                    cuts += 1
                    value = factor*sign
                    for a,l,r in rect:
                        value *= a
                    for v in product(*(a.live[l:r+1] for a,(_,l,r) in zip(ax,rect))):
                        route[f][v] += value
            for u in pset:
                # Expected signed segment through x[j] from old to new.
                value = sign*sum(old.P[v][u[j]]-new.P[v][u[j]] for v in range(x[j]+1))
                for i,h in enumerate(state):
                    if i!=j:
                        value *= h.P[x[i]][u[i]]
                route[f][u] -= value
    assert all(not clean(row) for row in route)
    assert cur[0].P[-1][0]==0
    resist = sum(x*x for x in ax[0].d)
    assert all(cur[0].P[-1][i+1]-cur[0].P[-1][i]==d*d/resist
               for i,d in enumerate(ax[0].d))
    # Each sampled column is a legal circulation independent of the scales.
    count = 0
    for e,(p,q) in enumerate(edge):
        for h in ({m:1},grid.channels[e%L,e//L%L]):
            count += 1
            out = defaultdict(int,{e:1})
            points = [list(p),list(q)]
            for j,old,new,state in updates:
                targets = sample([new if i==j else s for i,s in enumerate(state)],p,q,rng)
                for point,target,coeff in zip(points,targets,(-1,1)):
                    while point[j]!=target[j]:
                        d = 1 if point[j]<target[j] else -1
                        u = tuple(point)
                        v = unit(u,j,d)
                        add(out,grid.paths[min(u,v),max(u,v)],coeff*d)
                        point[j] += d
            assert all(v[0] in (0,L) for v in points)
            add(out,h.items(),(points[1][0]-points[0][0])//L)
            bal = defaultdict(int)
            for f,w in out.items():
                a,b = edge[f]
                bal[vertex(a,L)] += w
                bal[vertex(b,L)] -= w
            assert not clean(bal)
    print('L ordinary tensors boxes columns',L,m,tensors,cuts,count)


if __name__=='__main__':
    for L in (2,4):
        run(L)
