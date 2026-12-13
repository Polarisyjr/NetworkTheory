"""Exact compensation at a prescribed circulation and envelope comparisons."""
from random import Random
from random_curve import Q,projection
from test_curve_locality import resolvent


def one(rng,k,side):
    B = 8192*16
    gamma = Q(1,64*16)
    n = rng.randint(2,5)
    h = [(i,(i+1)%n,1) for i in range(n)]
    h += [(*rng.sample(range(n),2),1) for _ in range(rng.randint(1,4))]
    m = len(h)
    e = rng.randrange(m)
    u = Q(1)
    w = u/2**k
    r = w*(1+Q(rng.randint(10,90),100))
    g = w*Q(rng.randint(1,15),1024)
    d = r-g
    old = Q(rng.randint(1,49),100)
    coef = 1/(B*w*w)
    if k==3:
        # The shifted central quadratic still has its minimum at 1/2.
        new = old+u*u*g/(w*w*(u/2-d))
        grad = lambda z: z*(u/2-d)/(B*u*u)
        inc = (new-old)/(B*u*u)
        fixed = 1/u**2
        factor = 1-g/(u/2-d)
    else:
        new = old+2*g/w
        grad = lambda z: (2*w*(1+z)-d)/(4*B*w*w)
        inc = Q(0)
        fixed = 1/u**2+1/(16*w*w)
        factor = Q(1)
    assert 0<new<1 and grad(new)==grad(old)+g*coef
    H = [Q(rng.randint(1,20)) for _ in h]
    H[e] = fixed+(old/(B*u*u) if k==3 else 0)+coef
    J = H[:]
    J[e] += inc-coef
    assert H[e]-J[e]==factor*coef and 0<=H[e]-J[e]<=gamma*J[e]
    x = [d if side==0 else u-d]*n+[Q(0)]*(m-n)
    # Close the extra edge with its return path on the circuit.
    if e>=n:
        x[e] = x[0]
        a,b,_ = h[e]
        while b!=a:
            x[b] += x[e]
            b = (b+1)%n
    c = [Q(rng.randrange(-2,3)) for _ in h]
    b = [p*q+cost for p,q,cost in zip(H,x,c)]
    bp = b[:]
    bp[e] -= (H[e]-J[e])*x[e]
    for A,rhs in ((H,b),(J,bp)):
        assert projection(n,h,A,[z-cost for z,cost in zip(rhs,c)])==x

    def envelope(A,f):
        columns = [projection(n,h,A,[Q(i==j) for i in range(m)]) for j in range(m)]
        R = [[abs(columns[j][i])*A[j] for j in range(m)] for i in range(m)]
        v = projection(n,h,A,[-z for z in c])
        return resolvent(R,list(map(abs,v)),f),columns[e][e]
    before,_ = envelope(H,4*gamma)
    after,p = envelope(J,6*gamma)
    assert all(a<=b for a,b in zip(before,after))
    jac = 1+(H[e]-J[e])*p
    assert 1<=jac<=1+gamma
    F = [q*(1+gamma*Q(rng.randint(-10,10),10)) for q in H]
    strict,_ = envelope(H,gamma)
    assert all(abs(v)<=z for v,z in zip(projection(n,h,F,[-a for a in c]),strict))


if __name__=='__main__':
    rng = Random(111796)
    for i in range(120):
        one(rng,(3,4,9)[i%3],i%2)
    print('exact gradient transfers, projection envelopes and perturbations',120)
