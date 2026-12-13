"""Shared toll capacities, exhaustive small cuts, long chains and face grids."""
from random import Random
from test_walk_pack import cut,check_flow
from walk_slots import certified,exact,slots


def random_checks():
    rng = Random(84019)
    cycles = trials = 0
    for n in range(2,9):
        for _ in range(50):
            a = [(rng.randrange(n),rng.randrange(n),rng.randint(1,40))
                 for _ in range(rng.randrange(4*n+1))]
            opt = cut(n,a)
            h = rng.randint(1,8)
            y,x,z,side,d,(big,small,paid,r),stats = slots(n,a,0,n-1,h)
            check_flow(n,a,y,x,z)
            cycles += stats[0]
            assert (h+1)*opt <= big+min(small,(n-1)*opt)
            assert big*r <= 2*paid <= 2*h*x
            assert sum(c for u,v,c in a if u in side and v not in side)>=opt
            y,x,z,h,bound,_ = certified(n,a,0,n-1)
            check_flow(n,a,y,x,z)
            if opt:
                assert opt*z<=16*(1+h.bit_length())*x
                assert h<4*n and h*opt<=4*sum(c for _,_,c in a)
            else:
                assert h==x==bound==0
            v,f,side,_ = exact(n,a,0,n-1)
            assert v==opt
            check_flow(n,a,f,v)
            assert 0 in side and n-1 not in side
            trials += 1
    assert cycles>0
    print("enumerated cuts",trials,"cycle pushes at sampled budgets",cycles)


def snake(k,exit_first):
    t = 1+k*(k+1)
    a = []
    for i in range(k):
        x = 1+i*(k+1)
        a.append((0,x,1))
        a.extend((j,j+1,1) for j in range(x,x+k))
        row = [(x+k,t,1)]
        if i+1<k:
            row.insert(0,(x+k,x+k+1,1))
        a.extend(reversed(row) if exit_first else row)
    return t+1,a


def ordering(k):
    n,a = snake(k,False)
    for h in (1,k//2,k-1):
        y,x,z,side,d,(big,small,paid,r),stats = slots(n,a,0,n-1,h)
        assert x==r and big==paid==0 and small>=(h+1)*k
        assert sum(c for u,v,c in a if u in side and v not in side)>=k
    h = certified(n,a,0,n-1)[3]
    assert h>=k
    _,b = snake(k,True)
    assert certified(n,b,0,n-1)[3]==1
    assert exact(n,a,0,n-1)[0]==k
    print('chains, arcs, first accepted budget in each order',k,len(a),h,1)


def grid(h,seed):
    n = h**3
    rng = Random(seed)
    arcs = [(i,i+d,1) for d in (1,h,h*h) for i in range(n)
            if (i//d)%h<h-1 and (not seed or rng.randrange(4))]
    arcs += [(n,i,1) for i in range(h*h)]+[(i,n+1,1) for i in range(n-h*h,n)]
    v,_,_,record = exact(n+2,arcs,n,n+1)
    if not seed:
        assert v==h*h
    print('face grid',h,seed,v,[b for b,_,_ in record])


if __name__=='__main__':
    random_checks()
    for h in (3,4,6):
        for seed in (0,3):
            grid(h,seed)
    for k in (8,12,16):
        ordering(k)
