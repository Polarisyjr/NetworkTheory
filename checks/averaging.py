"""M62. Recover a weak M49 vector from approximate conservation with lagged errors."""
from fractions import Fraction as Rat

from deficit import div, mass, residual


def combine(n, arcs, s, t, K, history):
    """Each (h,z) has D(h+z)=K*chi and 8|z| <= previous h. No hidden oracle."""
    u = [c for _,_,c in arcs]
    demand = [K*((v==s)-(v==t)) for v in range(n)]
    assert s != t and K>0 and all(0<=c<=2*K for c in u)
    old = u
    den = 0
    center = [0]*len(u)
    total = [0]*len(u)
    for h,z in history:
        assert len(h)==len(u)==len(z)
        assert all(0<=a<=c and 8*abs(b)<=r for a,b,c,r in zip(h,z,u,old))
        flow = [a+b for a,b in zip(h,z)]
        assert div(n,arcs,flow)==demand
        power = den+1
        den += power
        total = [v+power*a for v,a in zip(total,flow)]
        center = [v+power*a for v,a in zip(center,h)]
        assert all(8*abs(v-y)<=c+2*y for v,y,c in zip(total,center,u))
        old = h
    assert den >= max(1,len(u))
    # Multiplying by 4/5 absorbs the upper-side correction.
    x = [Rat(4*v,5*den) for v in total]
    cost = mass(residual(n,arcs,x,demand))
    cost += sum(max(0,-z,z-c) for z,c in zip(x,u))
    assert 2*cost <= K
    return x


def hidden_cut(H):
    """M63. Even a reciprocal potential can lose the only useful forward edge."""
    assert H>=128 and H & (H-1)==0
    copies = 17*H
    K = 1 << (8*(4*copies+9+4)-1).bit_length()
    q = K//H
    # s, a, b, t. Both internal pairs carry K net in h.
    arcs = [(1,2,2*K)] + [(3,0,2*K)]*8
    for a,b in ((0,1),(2,3)):
        arcs.extend([(a,b,q)]*copies + [(b,a,q)]*copies)
    P = [Rat(H,16*K),0,Rat(H,16*K),0]
    h = [1/(Rat(1,c)+max(0,P[b]-P[a])) for a,b,c in arcs]
    p = h[0]
    assert p==Rat(16*K,H+8) and h[:9]==[p]*9
    z = [0] + [-(K+7*p)/8]*8
    for _ in range(2):
        z += [0]*copies + [(K-p)/copies]*copies
    assert all(8*abs(v)<=c for v,(_,_,c) in zip(z,arcs))
    assert div(4,arcs,[a+b for a,b in zip(h,z)])==[K,0,0,-K]
    return K,arcs,h,z
