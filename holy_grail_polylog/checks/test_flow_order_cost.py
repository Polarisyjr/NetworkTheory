"""Rational guarantees for the multi-phase covering sweep."""
from itertools import product
from random import Random

from deficit import div, residual
from flow_order_cost import ordered_cover, value, dual2, price_step


def check_cover():
    rng = Random(671)
    full = bad = 0
    for j in range(1400):
        small = j<160
        n = rng.randint(1,5 if small else 40)
        cols = []
        for _ in range(rng.randint(1,6 if small else 4*n)):
            l,r = sorted(rng.sample(range(n+1),2))
            cols.append((l,r,rng.randint(0,3 if small else 256),rng.randrange(50)))
        room = [sum(c for l,r,c,p in cols if l<=i<r) for i in range(n)]
        d = [rng.randint(-3,c+int(j%7==0)) for c in room]
        k = rng.randint(1,10)
        cut,x,lam = ordered_cover(d,cols,k)
        if cut is not None:
            bad += 1
            assert room[cut]<d[cut]
            continue
        full += 1
        feasible = lambda z: all(sum(t for t,(l,r,c,p) in zip(z,cols) if l<=i<r)>=v
                                 for i,v in enumerate(d))
        cost = lambda z: sum(t*p for t,(l,r,c,p) in zip(z,cols))
        assert feasible(x) and all(0<=t<=c for t,(_,_,c,_) in zip(x,cols))
        lower = value(d,cols,lam)
        assert lower<=cost(x) and k*cost(x)<=2*(k+1)*lower
        if small:
            opt = min(cost(t) for t in product(*(range(c+1) for l,r,c,p in cols))
                      if feasible(t))
            assert lower<=opt<=cost(x)
    print('interval systems feasible refuted',full,bad)


def check_price():
    rng = Random(7701)
    success = bad = 0
    for j in range(500):
        n = rng.randint(2,19)
        edges = [(*rng.sample(range(n),2),rng.randint(1,127)) for _ in range(4*n)]
        anchor = [rng.randint(0,u) for a,v,u in edges]
        p = [rng.randrange(-400,401) for _ in range(n)]
        opt = [rng.randrange(-400,401) for _ in range(n)]
        _,f = dual2(edges,[0]*n,anchor,opt)
        b = div(n,edges,f)
        if j%5==0:
            b[0] += 700
            b[1] -= 700
        level = [s-t for s,t in zip(p,opt)]
        if j%3==0:
            level = [rng.randrange(6) for _ in range(n)]
        cut,q,z,lb = price_step(n,edges,b,anchor,p,level)
        if cut:
            assert sum(b[i] for i in cut)>sum(u for a,v,u in edges if a in cut and v not in cut)
            bad += 1
            continue
        success += 1
        val,y = dual2(edges,b,anchor,p)
        nxt,_ = dual2(edges,b,anchor,[a+t for a,t in zip(p,q)])
        cost2 = sum((a-x)**2-(t-x)**2-2*(a-t)*(p[i]-p[v])
                    for (i,v,u),x,t,a in zip(edges,anchor,y,z))
        assert all(0<=t<=u for t,(_,_,u) in zip(z,edges))
        d = residual(n,edges,z,b)
        assert all(sum(a for a,r in zip(d,level) if r<=v)<=0 for v in set(level))
        assert 0<=2*lb<=nxt-val and cost2<=12*lb+len(edges)
        if j%3 and j%5:
            optimum,_ = dual2(edges,b,anchor,opt)
            assert nxt<=optimum and optimum-val<=cost2
    print('mixed-cost graph sweeps checked refuted',success,bad)


if __name__=='__main__':
    check_cover()
    check_price()
