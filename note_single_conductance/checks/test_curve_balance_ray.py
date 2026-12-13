"""Exact checks and a separate floating-point stress test. Run with Python 3."""
from fractions import Fraction as Q
from itertools import product
from random import Random

from curve_balance_ray import (balanced, fit, from_binary_optimum, initial_rates,
                               interval, mixed_chains, rates)
from deficit import div


def ladder(k):
    # Use the grid embedding of test_curve_balance_ladder, including both rails.
    chains = []
    def add(path, forward):
        signs = [1]*forward+[-1]*(len(path)-1-forward)
        chains.append((path[0],path[-1],path[1:-1],signs))
    add([(0,y,0) for y in range(5)],2)
    end = 12*k*k-2
    for z in range(2,2*k+1,2):
        for y in (0,4):
            add([(0,y,t) for t in range(z-2,z+1)],1)
            for j in range(k*k):
                a = 12*j
                if j:
                    add([(x,y,z) for x in range(a-2,a+1)],1)
                for dy, count in ((0,8),(-1,4),(1,4)):
                    row = [(x,y+dy,z) for x in range(a,a+11)]
                    if dy:
                        row = [(a,y,z)]+row+[(a+10,y,z)]
                    add(row[::-1] if y else row,count)
        add([(end,0,z)]+[(end+1,y,z) for y in range(5)]+[(end,4,z)],3)
    raw, p = mixed_chains(chains)
    assert len(raw) == 72*k**3+6*k+4
    assert len(set(frozenset((a,b)) for a,b,_ in raw)) == len(raw)
    assert all(sum(abs(x-y) for x,y in zip(a,b)) == 1 for a,b,_ in raw)
    m = len(raw)
    edges = raw+[(b,a,1) for a,b,_ in raw]
    cost = [0]*m+[2]*m
    w = fit(edges, cost, p, list(range(m))*2)
    lam = rates(edges,cost,w,p)
    assert lam[:m] == lam[m:]
    assert sum(w) == 2*m+54*2*k**3 < 4*m
    assert not balanced(edges,rates(edges,cost,[1]*(2*m),p))
    print('ladder k, raw edges excluding terminal, mass, budget',k,m,sum(w),4*m)


def binary():
    rng = Random(8191)
    cases = unique = 0
    for _ in range(72):
        n = 4
        raw = [(i,(i+1)%n,1) for i in range(n)] + [(0,2,1)]
        edges = raw+[(j,i,1) for i,j,_ in raw]
        cost = [rng.randrange(-3,4) for _ in edges]
        opts = sorted((sum(a*b for a,b in zip(cost,x)),x)
                      for x in product((0,1),repeat=len(cost)) if not any(div(n,edges,x)))
        cases += 1
        try:
            p,w = from_binary_optimum(n,edges,cost,opts[0][1])
        except ValueError as e:
            assert str(e) == 'not a unique optimum' and opts[0][0] == opts[1][0]
            continue
        assert opts[0][0] < opts[1][0]
        speed = rates(edges,cost,w,p)
        assert speed == initial_rates(n,edges,cost,w)
        assert tuple(int(s>0) for s in speed) == opts[0][1]
        assert balanced(edges,speed)
        assert len(set(map(abs,speed))) == 1
        unique += 1
    assert 0 < unique < cases
    print('enumerated instances, unique', cases, unique)


def stress():
    import numpy as np
    # Two genuinely coupled circuits, no isolated terminal appendage.
    raw = [(0,1,1),(1,2,1),(0,2,1),(2,3,1),(0,3,1)]
    edges = raw+[(j,i,1) for i,j,_ in raw]
    cost = [0]*len(raw)+[2]*len(raw)
    p = [Q(0),Q(1,2),Q(1),Q(3,2)]
    w0 = fit(edges,cost,p,list(range(len(raw)))*2)
    D = np.zeros((4,len(edges)))
    for k,(i,j,_) in enumerate(edges):
        D[i,k], D[j,k] = 1,-1
    D = D[:-1]
    u = np.ones(len(edges))
    for eps in (Q(0),Q(1,100000),Q(1,3)):
        w = list(w0)
        w[0] += eps
        speed = rates(edges,cost,w,p)
        assert balanced(edges,speed) == (eps == 0)
        lam = np.array(speed,float)
        mass = np.array(w,float)
        bounds = []
        measured = []
        for k in range(-4,14):
            mid, radius = (1/32,1/32) if k == -4 else (1.5*2**(k-1),.5*2**(k-1))
            b,d = interval(D,u,mass,lam,mid,radius,48)
            a = np.sqrt(mass)*(1+abs(lam)*mid)
            L = (D/a**2)@D.T
            for t in np.linspace(mid-radius,mid+radius,11):
                v = lam*t
                s = np.sqrt(4+v*v)
                dy = v/(4+2*s)
                der = v/(s*(2+s))
                for x,cap in ((dy,b),(der,d)):
                    rhs = D@x
                    val = np.sqrt(max(0,rhs@np.linalg.solve(L,rhs)))
                    assert val <= cap+1e-9
                measured.append(np.sqrt(max(0,(D@dy)@np.linalg.solve(L,D@dy))))
            bounds.append((b,d))
        peaks = np.max(bounds,axis=0)
        assert (max(peaks) < 1/128) == (eps != Q(1,3))
        print('weight perturbation, peak bounds, sampled defect',eps,peaks,max(measured))


if __name__ == '__main__':
    for k in (1,2,4):
        ladder(k)
    binary()
    stress()
