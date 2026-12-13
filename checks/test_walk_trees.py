"""Repricing, rebuilding and exact directed flow with two-tree circuits."""
from random import Random
from test_walk_pack import cut,check_flow
from walk_pack import power
from walk_trees import adaptive,exact


def grid(h, seed):
    n = h**3
    rng = Random(seed)
    arcs = [(i,i+d,1) for d in (1,h,h*h) for i in range(n)
            if (i//d)%h<h-1 and (not seed or rng.randrange(4))]
    arcs += [(n,i,1) for i in range(h*h)]+[(i,n+1,1) for i in range(n-h*h,n)]
    v,_,_,steps,runs = exact(n+2,arcs,n,n+1,audit=True)
    if not seed:
        assert v == h*h
    print('face grid',h,seed,v,steps,runs)


def checks():
    rng = Random(11207)
    for n in (3,4,5,7):
        arcs = [(a,b,rng.randrange(1,12)) for a in range(n)
                for b in range(n) if a!=b and rng.randrange(3)==0]
        arcs += [(0,1,7),(1,n-1,6)]
        opt = cut(n,arcs)
        for constant in (False,True):
            y,f,z,r = adaptive(n,arcs,0,n-1,constant,True)
            check_flow(n,arcs,y,f,z)
            approx = 128 if constant else 8*power(sum(c for a,b,c in arcs).bit_length()+3)
            assert opt*z <= approx*f and r>0
        assert exact(n,arcs,0,n-1,audit=True)[0]==opt
    print('both price schedules vs all cuts',4)


if __name__ == '__main__':
    checks()
    for k in (4,8,16):
        arcs = [(i,i+1,1) for i in range(3) for _ in range(k)]
        y,f,z,r = adaptive(4,arcs,0,3,audit=True)
        check_flow(4,arcs,y,f,z)
        print('three bundles',k,r)
    for h in (2,3,4):
        for seed in (0,3):
            grid(h,seed)
