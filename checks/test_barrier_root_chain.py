"""Old root equations in rationals, then scalar shooting on the reflected
half of the new root trial. Use beta=1 and four coupling probes per round.
"""
from fractions import Fraction as F
from math import hypot
from test_barrier_chain import DELTA,drain,DROP


def parameters(h):
    n = h+1
    delta = F(DELTA)
    H = int(128*n*n/delta)
    eps = F(1,H)
    P = H-1/(1-eps)
    eta = H/P
    m = 64*n/(delta*eps)
    assert m.denominator==1
    def grad(x):
        return 1/(1-x)-1/x
    assert grad(eps)==-P and grad(1-eps)==P
    assert eta*(P/H)==eps*H
    assert -eta*(P/H)==(1-eps-H*eps)*H
    # Actual root sizes for the two rails, two attachments and directed leaves.
    edges = 4+16*H*H*n+4+2*h+2*m*(H+2)
    total = 4+16*H*H*n+4+2*h*H+2*m*(H+2)*H
    vertices = 4+2*n+4*m
    exponent = (int(128*(edges+1)*(total+1))-1).bit_length()
    T = (1<<14)*(edges+1)*exponent
    M = (1<<14)*vertices*T
    t = 1/(M*eta)
    assert 0<t<(1+delta)*t<1
    assert 1/((1+delta)*t*M*H**2)==eps/((1+delta)*P)
    return H,float(eps),float(P),float(m)


def attempt(h,prefix,alpha,pars):
    H,eps,P,count = pars
    delta = DELTA*P
    leak = eps/((1+DELTA)*P*alpha)

    def supply(z):
        # Use the original signed y=-z. Complement incoming negative-leaf
        # variables so all d arcs point from the leaf to the chain.
        def leaf(sign,d):
            drive = -z-sign*delta
            v = 0.
            for _ in range(7):
                # At sign=+1 the old coordinate is eps, at -1 it is 1-eps.
                g = P-sign*(drive-v)
                slack = 2/(2+g+hypot(2,g))
                c = 1/(1/(slack*eps)+1/((1-slack)*(1-eps)))
                v = d*c*drive/(leak+d*c)
            # Independent check with the inverse gradient at the final v.
            g = P-sign*(drive-v)
            slack = 2/(2+g+hypot(2,g))
            assert abs(slack-eps)<eps/1000
            assert abs(leak*v/d-sign*(slack-eps))<1e-14*eps
            return leak*v
        return count*(leaf(1,1)+leaf(-1,H+1))

    def drop(current):
        # I = 8 H times the centered physical displacement.
        assert 0<=current<4*H
        return current/(1-(current/(4*H))**2)

    def shoot(current):
        z = drop(current)
        selected = prefix
        for j in range(h,0,-1):
            if z>delta:
                return float('inf'),selected
            d = drain(2*z,j<=prefix)
            if j>prefix and d>=DROP:
                selected = max(selected,j)
            current += 2*d+leak*z
            if current>delta:
                return float('inf'),selected
            before = z+drop(current)
            if j>prefix:
                assert before>=(1+4/9)*z-1e-11
            z = before
        if z>delta:
            return float('inf'),selected
        return current+leak*z+2*drain(z/H,True)/H-supply(z),selected

    lo,hi = 0.,delta
    assert shoot(lo)[0]<0<shoot(hi)[0]
    for _ in range(h+100):
        mid = (lo+hi)/2
        if mid==lo or mid==hi:
            break
        if shoot(mid)[0]>0:
            hi = mid
        else:
            lo = mid
    residual,selected = shoot(lo)
    upper,other = shoot(hi)
    assert residual<=0<=upper and upper<float('inf')
    assert selected==other and hi-lo<=1e-14*hi
    return selected,drop(lo)


def run(h):
    pars = parameters(h)
    prefix = rounds = biggest = 0
    while prefix<h:
        z = h-prefix
        new = max(attempt(h,prefix,a,pars)[0] for a in (1.,4/z**2,2.**-20,2.**20))
        assert prefix<new<=h
        biggest = max(biggest,new-prefix)
        prefix = new
        rounds += 1
    _,tail = attempt(h,h,1.,pars)
    assert tail>1
    return rounds,biggest,int(tail)


if __name__=='__main__':
    for h in (8,32,128,512):
        print('root length, rounds, max new, floor tail',h,*run(h))
