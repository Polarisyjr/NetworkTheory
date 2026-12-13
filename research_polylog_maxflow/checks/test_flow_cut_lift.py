"""Minimum-energy section and exact rank of deviations from block averages."""
from random import Random
from fractions import Fraction

from curve_grid import cube
from deficit import div
from flow_cut_groups import (average, basis, directions, electrical_lift, project,
                             rank, ranks, totals)


def check(n,e,ids):
    cols,d = directions(n,e,ids)
    r,q,_ = ranks(n,e,ids)
    assert d==r+q-max(ids,default=0)
    assert cols==[project(n,e,z) for z in basis(ids)]
    assert rank(cols)==q
    assert rank([tuple(x-y for x,y in zip(z,average(e,ids,z))) for z in cols])==d
    return cols,d


def certify(n,e,ids,cols,b):
    z = electrical_lift(e,ids,cols,b)
    assert z is not None and totals(e,ids,z)==b
    y = div(n,e,[x*u for x,(_,_,u) in zip(z,e)])
    assert not any(y[2:])
    return min(z)>=0 and max(z)<=1


def unit_optimum(n,e):
    # Independent residual searches. Check both witnesses on the input arcs.
    used = [0]*len(e)
    assert all(u==1 for _,_,u in e)
    while True:
        pred = {0:None}
        todo = [0]
        for v in todo:
            for i,(a,b,_) in enumerate(e):
                if used[i]:
                    a,b = b,a
                if a==v and b not in pred:
                    pred[b] = (a,i)
                    todo.append(b)
        if 1 not in pred:
            cut = sum(a in pred and b not in pred for a,b,_ in e)
            assert div(n,e,used)==[cut,-cut]+[0]*(n-2)
            return cut
        v = 1
        while v!=0:
            v,i = pred[v]
            used[i] ^= 1


def run():
    rng = Random(59)
    for _ in range(100):
        n = 7
        e = [(*rng.sample(range(n),2),rng.randint(1,23)) for _ in range(12)]
        ids = list(range(1,5))+[rng.randrange(5) for _ in range(8)]
        cols,d = check(n,e,ids)
        z = project(n,e,[rng.randrange(-3,4) for _ in e])
        y = electrical_lift(e,ids,cols,totals(e,ids,z))
        assert y is not None and totals(e,ids,y)==totals(e,ids,z)
        assert sum(u*x*(t-x) for x,t,(_,_,u) in zip(y,z,e))==0
    print('rank, projection, section and orthogonality checks',100)
    for l in [4,8,16,32]:
        e = [(2*j,2*j+1,1) for j in range(l)]
        e += [(2*j,2*j+2,1) for j in range(l-1)]
        e += [(2*j+3,2*j+1,1) for j in range(l-1)]
        ids = [int(a==0)*(1+int(b!=1)) for a,b,u in e]
        cols,d = check(2*l,e,ids)
        assert d==1
        assert all(certify(2*l,e,ids,cols,[a,b]) for a in [0,1] for b in [0,1])
        print('ladder rungs, m, groups, projections, all corners feasible',l,len(e),2,d,True)
    for copies in [1,4,12]:
        # Three-rung cells in a two-row strip, alternating top/bottom entrance.
        e = []
        prev = 0
        middle = []
        for j in range(copies):
            a,b,c,x,y,w = range(2+6*j,8+6*j)
            e += [(prev,a,1),(a,b,1),(b,c,1),(x,y,1),(y,w,1),
                  (a,x,1),(c,w,1),(y,b,1)]
            middle.append(len(e)-1)
            prev = w
        e.append((prev,1,1))
        n = 2+6*copies
        ids = [1]+[0]*(len(e)-1)
        cols,d = check(n,e,ids)
        z = electrical_lift(e,ids,cols,[1])
        assert d==1 and unit_optimum(n,e)==1
        assert [i for i,x in enumerate(z) if x<0]==middle
        assert all(z[i]==Fraction(-1,5) for i in middle)
        print('three-rung cells, m, negative arcs, value each',copies,len(e),len(middle),z[middle[0]])
    for l in [3,4]:
        for seed in [42,43,44]:
            n,e = cube(l,seed,False)
            ids = [0]*len(e)
            b = []
            for i,(a,v,u) in enumerate(e):
                if 0 in (a,v):
                    b.append(int(a==0))
                    ids[i] = len(b)
            cols,d = directions(n,e,ids)
            ok = certify(n,e,ids,cols,b)
            z = electrical_lift(e,ids,cols,b)
            print('cube L seed m k d upper optimum negative overfull certified',
                  l,seed,len(e),len(b),d,sum(b),unit_optimum(n,e),
                  sum(x<0 for x in z),sum(x>1 for x in z),ok)


if __name__=='__main__':
    run()
