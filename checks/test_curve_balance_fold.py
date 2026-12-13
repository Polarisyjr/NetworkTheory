"""Check signed averaging, arbitrary feasible points, and a through-flow grid."""
from fractions import Fraction as Q
from random import Random
from itertools import product

from curve_balance_fold import average, basis, project, refine, weights
from random_curve import lift
from deficit import div


def check(n,edges,cost,rng):
    ids,history = refine(n,edges,cost)
    w = weights(ids)
    assert min(w)>=1 and sum(w)<=2*len(ids)
    for b in basis(ids):
        assert sum(a*abs(x) for a,x in zip(w,b))>=Q(len(ids),history[-1])
    for _ in range(4):
        z = [rng.randrange(-3,4) for _ in edges]
        f = project(n,edges,z)
        g = average(ids,f)
        assert g == project(n,edges,average(ids,z))
        assert max(map(abs,g))<=max(map(abs,f))
        assert not any(div(n,edges,[u*x for (_,_,u),x in zip(edges,g)]))
        assert sum(u*c*(x-y) for (_,_,u),c,x,y in zip(edges,cost,f,g)) == 0
    return ids,history


def grid(L):
    # Identify the two x faces. Each interior slice has oriented unit squares.
    # No underlying edge appears twice. The two terminals are new labels.
    vertices = {(x,y,z):2+i for i,(x,y,z) in enumerate(
        product(range(1,L),range(L),range(L)))}
    def vertex(x,y,z):
        return 0 if x==0 else 1 if x==L else vertices[x,y,z]
    raw = [(vertex(x,y,z),vertex(x+1,y,z),1)
           for x,y,z in product(range(L),repeat=3)]
    for x in range(1,L):
        for y,z in product(range(L-1),repeat=2):
            if (x+y+z)%2:
                continue
            row = [vertex(x,y+i,z+j) for i,j in [(0,0),(1,0),(1,1),(0,1)]]
            for i,j in zip(row,row[1:]+row[:1]):
                raw.append((i,j,1))
    assert len({frozenset((i,j)) for i,j,_ in raw})==len(raw)
    return len(vertices)+2,raw


def maximal(n,raw):
    out = [set() for _ in range(n)]
    rev = [set() for _ in range(n)]
    for a,b,_ in raw:
        out[a].add(b)
        rev[b].add(a)
    for adj,x in ((out,0),(rev,1)):
        reached = {x}
        q = [x]
        for v in q:
            for y in adj[v]-reached:
                q.append(y)
                reached.add(y)
        assert len(reached)==n


if __name__=='__main__':
    rng = Random(191)
    for L in (2,3,4):
        n,raw = grid(L)
        maximal(n,raw)
        edges,c = lift(raw,0,1)
        ids,h = check(n,edges,c,rng)
        assert h[-1]<=6
        # The midpoint displacement for all straight s-t lines at saturation.
        x = [1 if i<L**3 else Q(1,2) for i in range(len(raw))]
        x += [L*L]+[0]*(len(raw)+1)
        assert not any(div(n,edges,x))
        z = [Q(v,u)-Q(1,2) for v,(_,_,u) in zip(x,edges)]
        folded = average(ids,z)
        y = [u*(v+Q(1,2)) for v,(_,_,u) in zip(folded,edges)]
        assert not any(div(n,edges,y)) and all(0<=v<=u for v,(_,_,u) in zip(y,edges))
        assert sum(a*b for a,b in zip(y,c)) == -L*L
        print('grid side, vertices, augmented arcs, dimensions, flow',L,n,len(c),h,L*L)
    histories = []
    for _ in range(50):
        n = 5
        raw = [(i,(i+1)%n,rng.randrange(1,5)) for i in range(n)]
        edges,c = lift(raw,0,2)
        _,h = check(n,edges,c,rng)
        histories.append(h)
    print('varied capacities, refinements, max dimension',len(histories),
          sum(len(h)>1 for h in histories),max(h[-1] for h in histories))
    raw = [(i,(i+1)%6,1) for i in range(6)]
    raw += [(1,3,1),(3,5,1),(0,4,1),(3,1,1)]
    edges,c = lift(raw,0,2)
    _,h = check(6,edges,c,rng)
    assert h == [11,21]
    print('strict refinement',h)
    for m in (4,8,16):
        edges,c = lift([(0,1,i+1) for i in range(m)],0,1)
        _,h = check(2,edges,c,rng)
        assert h[-1] >= m
        print('parallel, dimension',m,h[-1])
