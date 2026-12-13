"""Uniform rescaling on two chains. The second uses exact symmetry reduction
and floating point secant iteration for two-edge paths with a grounded midpoint.
"""
from math import hypot
from test_barrier_chain import DELTA,DROP,R,trial,drain


def simple(h,selected,alpha):
    n = h+1
    eps = DELTA/(128*n*n)
    m0 = 32*n/(DELTA*eps)
    m1 = 1/eps**2
    vertices = n+1+m0+2*n*m1
    eta = 1/(10**6*vertices*n*n)
    leak = eta/alpha
    old = 1/eps-1/(1-eps)
    signal = DELTA*old

    def slack(q):
        g = old+signal-q
        return 2/(2+g+hypot(2,g))

    s0 = slack(0.)
    injection = m0*signal/(1/(eps*s0)+1/((1-eps)*(1-s0)))

    def conductance(q):
        # (f(0)-f(q))/q by the divided difference of the log gradient.
        s = slack(q)
        c = 1/(1/(s*s0)+1/((1-s)*(1-s0)))
        assert .9*eps**2<=c<=1.1*eps**2 and abs(s-eps)<eps/1000
        return c

    def path(left,right,direction,m):
        z = (left+right)/2
        for _ in range(6):
            a = conductance(direction*(left-z))
            b = conductance(direction*(z-right))
            t = a+b+leak
            z = (a*left+b*right)/t
        assert abs(a*(left-z)-b*(z-right)-leak*z)*m<1e-7
        return m*a*b/t,m*a*leak/t,m*b*leak/t

    p = [0.]*n+[0.]
    for _ in range(45):
        d = [leak]*n
        c = [0.]*n
        rhs = [injection]+[0.]*h
        x,y,_ = path(p[0],0.,1,m0)
        d[0] += x+y
        for j in range(n):
            for direction in (-1,1):
                x,y,z = path(p[j],p[j+1],direction,m1)
                c[j] += x
                d[j] += x+y
                if j<h:
                    d[j+1] += x+z
            if j:
                load = drain(p[j],j<=selected)
                t = load if j<=selected else min(load,R/2)
                slope = 1/(1/(.5-t)**2+1/(.5+t)**2)
                d[j] += slope
                rhs[j] += p[j]*slope-load
        error = max(abs(rhs[j]-d[j]*p[j]+c[j]*p[j+1]+
                        (c[j-1]*p[j-1] if j else 0.)) for j in range(n))
        if error<2e-10+2e-14*max(p):
            assert p[0]<2*signal and all(x>=y>=0 for x,y in zip(p,p[1:]))
            for j in range(selected+1,n):
                assert p[j-1]>=1.1*p[j]-1e-10
            return max([selected]+[j for j in range(selected+1,n)
                                   if drain(p[j],False)>=DROP]),p[h]
        for j in range(1,n):
            t = c[j-1]/d[j-1]
            d[j] -= t*c[j-1]
            rhs[j] += t*rhs[j-1]
        for j in range(h,-1,-1):
            p[j] = (rhs[j]+c[j]*p[j+1])/d[j]
    raise ArithmeticError((h,selected,alpha,error))


def run(h):
    s = steps = 0
    while s<h:
        z = h-s
        t,_ = trial(h,s,alpha=4/z**2)
        assert t>=s+(z+1)//2
        s = t
        steps += 1
    assert trial(h,h)[1]>1
    s = rounds = probes = largest = 0
    while s<h:
        z = h-s
        nxt = 0
        for alpha in (1.,4/z**2,2.**-60,2.**-120,2.**60):
            j,_ = simple(h,s,alpha)
            probes += 1
            nxt = max(j,nxt)
        assert s<nxt<=h
        largest = max(largest,nxt-s)
        s = nxt
        rounds += 1
    assert simple(h,h,1.)[1]>1
    return steps,rounds,probes,largest


if __name__=='__main__':
    for h in (8,32,128,512):
        print('length, original rounds, unit rounds, probes, max new',h,*run(h))
