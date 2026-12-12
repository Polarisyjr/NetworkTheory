"""M81. Pairwise symmetric eager M77 steps, using integer multiplicities."""
from math import isqrt
from dataclasses import dataclass


@dataclass
class Crossing:
    steps: tuple
    middle_old: int
    middle_new: int
    middle_error: int
    scale: int
    seeds: int
    distinct_moves: int
    control_moves: int


def example(r,J,*,B=None,H=None):
    assert r>=4 and J>=4 and not r&(r-1) and not J&(J-1)
    B = B or 128*J
    H = H or max(B*B,4096*r)
    m = 6*B*H+2*B+3*r
    K = 1<<(8*(2*m+5+r)-1).bit_length()
    assert K%(2*r*J)==0 and K%H==0
    T = 1<<(1024*J*(16*(m+1)*(2*K+1))**4).bit_length()
    F = K*T
    def f(u,drop):
        return (u*T*T)//(T+u*max(0,drop))
    def step(q,v):
        eta = min(T*T//(4*(isqrt(q-1)+1)),T*T*abs(v)//(4*q))
        assert eta>0
        return eta
    def paths(x):
        low,high = f(2*K//r,x),f((4*J+19)*K//(2*r*J),x)
        return (low,high,(low+high)*(r//2),(low*low+high*high)*(r//2))
    c = B*H
    const = c*(F//H)**2
    X = Y = Z = 0
    nx = ny = nz = 0
    # a and b touch disjoint groups. Each paired move is exactly two row steps.
    while True:
        u = f(K//H,X)
        lo,hi,p,sq = paths(X)
        d = 2*c*u
        R = d+p-B*F
        if J*abs(R)<=d+p+B*F:
            break
        assert R>0
        X += step(const+2*c*u*u+sq,R)
        nx += 1
    pair = 3*F//(4*r)
    prev = lo+hi+pair
    while True:
        u = f(K//H,X+Y)
        rev = f(K,Y)
        d = 2*c*u
        R = F+B*rev+d-B*F
        if J*abs(R)<=B*F+B*rev+d:
            break
        assert R>0
        Y += step(const+2*c*u*u+B*rev*rev,R)
        ny += 1
    assert J*abs(B*F-d-p)<=B*F+d+p
    assert J*(hi-lo)<=prev
    # Stage 2 adds the two rows {s,a} and {b,t}.
    while True:
        lo,hi,p,sq = paths(X-Z)
        rev = f(K,Y+Z)
        R = F+B*rev-p
        if J*abs(R)<=B*rev+p:
            break
        assert R>0
        Z += step(sq+B*rev*rev,R)
        nz += 1
    assert J*abs(B*F-d-p)<=B*F+d+p
    assert J*abs(F+B*rev+d-B*F)<=B*F+d+B*rev
    assert J*(hi-lo)<=lo+hi+pair
    assert J*(hi-lo)>2*prev
    assert 2*prev<lo+hi+pair
    start = lo+hi+pair
    # The two same-sign vertices in each pair get one joint move.
    x = X-Z
    control = 0
    shift = 0
    amounts = {}
    num = max(1,r//1024)
    def middle():
        inside = outside = iss = 0
        for q,count in amounts.items():
            l = paths(x+q-shift)[1]
            z = paths(x-q)[0]
            assert J*abs(l-z)<=l+z+pair
            inside += count*l
            outside += count*z
            iss += count*l*l
        ll,hh,_,_ = paths(x-shift)
        k = r//2-sum(amounts.values())
        assert J*abs(ll-hi)<=ll+hi+pair
        assert J*abs(hh-lo)<=hh+lo+pair
        inside += k*hh+(r//2)*ll
        outside += k*lo+(r//2)*hi
        iss += k*hh*hh+(r//2)*ll*ll
        return inside,outside,iss,hh
    for _ in range(num):
        inside,outside,iss,hh = middle()
        assert J*(hh-lo)>hh+lo
        step_pair = step(2*(hh*hh+lo*lo),2*(hh-lo))
        amounts[step_pair] = amounts.get(step_pair,0)+2
        while True:
            inside,outside,iss,hh = middle()
            ws = f(K,Y+Z+shift)
            assert J*abs(ws-rev)<=ws+rev
            assert J*abs(F+B*rev-outside)<=B*rev+outside
            assert J*abs(B*F-d-inside)<=B*F+d+inside
            assert J*abs(B*F-d-outside)<=B*F+d+outside
            assert J*abs(F+B*ws+d-B*F)<=B*F+d+B*ws
            R = F+B*ws-inside
            if J*abs(R)<=B*ws+inside:
                break
            assert R>0
            shift += step(iss+B*ws*ws,R)
            control += 1
    return Crossing((2*nx,2*ny,2*nz),prev,start,hi-lo,F,r,num,control)
