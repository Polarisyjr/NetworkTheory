"""Two vertices, capacity reference, exact inverse law and a flow-only prefix."""
from decimal import Decimal as Z, getcontext

getcontext().prec = 80
D = [1,-1,-1,1]
cost = [0,-1,2,2]


def gradient(pi,t):
    return [d*pi-t*c for d,c in zip(D,cost)]


def inverse(U,v):
    if v<0:
        return U-inverse(U,-v)
    return U/2+U*U*v/(4+2*(4+U*U*v*v).sqrt())


def center(U,t):
    lo,hi = Z('.4')*t,Z('.6')*t
    for _ in range(240):
        pi = (lo+hi)/2
        y = [inverse(U,v) for v in gradient(pi,t)]
        if sum(d*a for d,a in zip(D,y))>0:
            hi = pi
        else:
            lo = pi
    assert abs(sum(d*a for d,a in zip(D,y)))<Z('1e-56')
    return pi,y


def run(U):
    t = Z(1)
    delta = Z(1)/256
    lam = delta/8
    time = t+lam*(t+1/U)
    pi,y = center(U,t)
    target,_ = center(U,time)
    new = pi*(1+lam)
    g = gradient(new,time)
    gap = (target-new)*U/lam
    assert gap>Z('.4') and min(map(abs,g))>Z('.4')
    C = 2
    limit = 2**16*(1+C)*4*(1+512*U)
    tol = delta/(32*limit*4)
    assert tol<Z('.01')*lam/U
    # H=d/(2U) is normalized exactly at the capacity reference.
    norm_bound = 4/U
    p = 10
    steps = 0
    for phase in range(160):
        while True:
            s = [(1/a**2+1/(U-a)**2).sqrt() for a in y]
            x = [(b+1/a-1/(U-a))/(delta*h) for b,a,h in zip(g,y,s)]
            q = sum(d*a for d,a in zip(D,y))/(2*U*delta)
            r = abs(q)/2
            F = sum(a**p for a in x)/4+r**p
            if F<=2:
                break
            A = [d/(2*U*h) for d,h in zip(D,s)]
            size = sum(a*a for a in A).sqrt()
            assert size<norm_bound
            if r>=Z('.5'):
                print('U=%d scaled_gap=%.8g prob_bound=%.3g phases=%d y_steps=%d r=%.5g response=%.4g'
                      %(U,gap,norm_bound**2/2,phase+1,steps,r,size))
                return
            w = q*r**(p-2)
            gains = [a**(p-1)-b*w for a,b in zip(x,A)]
            scores = [abs(a)/(F+b**(p-2)) for a,b in zip(gains,x)]
            i = scores.index(max(scores))
            assert scores[i]>Z(1)/64
            dy = delta/(16*s[i])*(1 if gains[i]>0 else -1)
            y[i] += dy
            steps += 1
            assert 0<y[i]<U and steps<50000
        delta /= 2
    raise AssertionError('direction condition did not fail')


if __name__=='__main__':
    for power in [8,12,16,20]:
        run(Z(2)**power)
