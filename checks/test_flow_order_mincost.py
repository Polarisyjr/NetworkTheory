"""Exhaustive order selection is only a tiny-graph reference oracle."""
from itertools import product, permutations
from random import Random

from deficit import div
from flow_order_cost import cost_round,certified_cost,price_step,dual2


def trial(n,e,b,c):
    # Smaller scales suffice here since the output is explicitly certified.
    M = 2+n+len(e)+sum(u for i,j,u in e)+sum(map(abs,c))+sum(map(abs,b))
    T = 64*M*M
    den = 16
    p = [0]*n
    edges = [(a,v,u*den) for a,v,u in e]
    target = [a*den for a in b]
    x = [-T*w*den for w in c]
    for j in range(40):
        z = certified_cost(n,e,b,c,T,den,p,4*M*M)
        if z is not None:
            return z,j
        best = dual2(edges,target,x,p)[0]
        nxt = None
        for lev in permutations(range(n)):
            cut,q,_,_ = price_step(n,edges,target,x,p,lev)
            assert cut is None
            v = [a+t for a,t in zip(p,q)]
            val,_ = dual2(edges,target,x,v)
            if val>best:
                best,nxt = val,v
        if nxt is None:
            break
        p = nxt
    return None,j


def run():
    rng = Random(48)
    success = 0
    longest = 0
    for j in range(50):
        n = rng.randrange(2,5)
        e = [(*rng.sample(range(n),2),rng.randint(1,3)) for _ in range(6)]
        b = div(n,e,[rng.randint(0,u) for i,k,u in e])
        c = [rng.randint(-5,5) for _ in e]
        cost = lambda z:sum(t*w for t,w in zip(z,c))
        opt = min(cost(v) for v in product(*(range(u+1) for i,k,u in e)) if div(n,e,v)==b)
        z,j = trial(n,e,b,c)
        if z is not None:
            assert div(n,e,z)==b and cost(z)==opt
            success += 1
            longest = max(j,longest)
        # Also exercise all binary digits of rounding, with nonzero deficits.
        y = [rng.randint(0,256*u) for i,k,u in e]
        cost_round(n,e,b,c,y,256,1000)
    print('mincost exhaustively ordered and certified out of 50, max rounds',success,longest)
    assert success==50


if __name__=='__main__':
    run()
