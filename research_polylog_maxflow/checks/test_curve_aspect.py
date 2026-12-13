"""Exact small grids, forced representatives and aspect accounting."""
from collections import defaultdict
from fractions import Fraction as F
from random import Random
from curve_boxes import Grid,vertex,clean,add
from curve_aspect import Aspect,fold,levels,preimages


def run(L,R,trials):
    grid = Grid(L,14,missing_edges=False)
    rng = Random(30)
    m = grid.ret
    assert m==L**3+2*L*(L-1)**2
    hits = large = 0
    for _ in range(trials):
        obj = Aspect(grid,rng,R)
        A = obj.A
        plane = obj.plane()
        cache = {}
        trans = [defaultdict(int) for j in range(m)]
        for e,(p,q) in enumerate(grid.edges[:m]):
            col = obj.column(e)
            if p[0]==q[0]:
                assert e not in plane
                axial = any(grid.edges[j][0][0]!=grid.edges[j][1][0] for j in col)
                if axial:
                    assert A<L and obj.origin(p,A)!=obj.origin(q,A)
                    large += 1
            bal = defaultdict(int)
            col = defaultdict(int,col)
            add(col,[(m,plane.get(e,0)),(e,-1)])
            for j,v in col.items():
                x,y = grid.edges[j]
                bal[vertex(x,L)] += v
                bal[vertex(y,L)] -= v
            assert not clean(bal)
            col[e] += 1
            for j,v in col.items():
                if j!=m and v:
                    trans[j][e] = v
        for j in range(m):
            row = defaultdict(int)
            for o,b,sign in obj.hits(j):
                if (o,b) not in cache:
                    cache[o,b] = list(obj.cut(o,b))
                add(row,cache[o,b],sign)
                hits += 1
            assert clean(row)==trans[j]
    print('L ratio trials hits mixed_columns',L,R,trials,hits,large)


def count(L,R):
    A = min(L,R)
    flag = F(0)
    for b,w,a in levels(L,A):
        # Expected absolute movement and upper labels, without constants.
        assert F(a*R+w,a*R)<=2
        if b<L:
            assert F(w+(a*R if b>=A else 0),w)<=2
        assert F(w*w,R*a*w)<=1
        if b>=A and b<L:
            assert R*a==w
            flag += F(R,w*w)
    assert flag<=2
    for w in {w for b,w,a in levels(L,A)}:
        for start in range(-w+1,L):
            for j in range(L):
                n = sum(start<=x<start+w for x in preimages(j,L))
                assert n==sum(fold(x,L)==j for x in range(start,start+w))<=2
    if A<L:
        assert all(sum((x-s)%A==0 for s in range(L))*A==L
                   for x in range(1,L))


if __name__=='__main__':
    for L in (2,4,8,16):
        for R in (1,2,4,8,1<<30):
            count(L,R)
    for R in (1,2,4,1<<30):
        run(4,R,6)
    run(8,4,1)
