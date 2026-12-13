"""Unit-grid snake, forced bins, clock and sufficient expected-increase bound."""
from fractions import Fraction as F
from random_curve import parameters


def H(a):
    return 1/a**2+1/(1-a)**2


def neg_deriv(a):
    return 1/a-1/(1-a)


def scalar(K):
    delta = F(1,2**20*K)
    left,right = F(1,4),F(1,3)
    for _ in range(K.bit_length()+72):
        mid = (left+right)/2
        if H(mid)>16:
            left = mid
        else:
            right = mid
    assert H(left)>16>H(right) and right-left<delta/10000
    lo,hi = neg_deriv(right),neg_deriv(left)+delta/2
    assert 0<lo<hi<3
    # For every t in [lo,hi], bracket both signed roots by sign and square.
    for sign in (1,-1):
        far = left-delta if sign==1 else right+delta
        near = left-delta/10 if sign==1 else right+delta/10
        assert 9<H(far)<25 and 9<H(near)<25
        assert sign*(H(near)-16)>delta
        for t in (lo,hi):
            assert sign*(neg_deriv(far)-t)>0
            assert (neg_deriv(far)-t)**2>delta**2*H(far)
            assert (neg_deriv(near)-t)**2<delta**2*H(near)


def snake(k):
    plane = [(x,y) for y in range(1,k+1)
             for x in (range(1,k+1) if y%2 else range(k,0,-1))]
    order = [(0,1,1)]
    for z in range(1,k+1):
        order.extend((x,y,z) for x,y in (plane if z%2 else reversed(plane)))
    position = {p:i for i,p in enumerate(order)}
    assert len(position)==k**3+1
    assert all(sum(abs(x-y) for x,y in zip(a,b))==1 for a,b in zip(order,order[1:]))
    pairs = arcs = 0
    for a in order:
        for d in range(3):
            b = tuple(x+(i==d) for i,x in enumerate(a))
            if b not in position:
                continue
            arcs += 1
            pairs += abs(position[a]-position[b])==1
    assert arcs==3*k*k*(k-1)+1 and pairs==k**3
    long = 0
    for z in range(1,k):
        dist = [abs(position[x,y,z]-position[x,y,z+1]) for x,y in plane]
        assert sorted(dist)==list(range(1,2*k*k,2))
        long += sum(d>=k*k for d in dist)
    assert long>=(k-1)*(k*k//2)
    print('side cube_pairs long_vertical_pairs',k,arcs,long)


def tail(k):
    arcs = 3*k*k*(k-1)+1
    m = arcs+k*(k+1)
    P,_,_ = parameters(m,m)
    p = 32*P
    K = 2**24*P**4
    scalar(K)
    gamma = F(1,2**16*p*K)
    # Two columns per off-path pair, with at least k^2 entries above 1/2.
    mass = 2*(k-1)*(k*k//2)*F(k*k,4)
    assert p*p*gamma*mass/16>2*p*(2*arcs)
    print('log_side P K_bits positive_drift',k.bit_length()-1,P,K.bit_length(),True)


if __name__=='__main__':
    for size in (4,5,8,15):
        snake(size)
    for exponent in (64,128,256):
        tail(1<<exponent)
