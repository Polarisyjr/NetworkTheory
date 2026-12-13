"""Check the two projections on random affine spaces and two actual centers."""
import numpy as np
from numpy.linalg import norm, solve


def verify(x, dx, y, dy, h, dh, b, P):
    a = np.sqrt(y*h)
    q = x/y
    A, F = a*np.sqrt(q), b/np.sqrt(q)
    xi, alpha, beta = dx/x, dy/y, -dh/h
    da = .5*a*(alpha-beta)
    D = norm(a-b)
    M = max(norm(alpha,np.inf), norm(beta,np.inf))
    cap = 3*(D+D**2)*M+2*norm(da)
    assert abs(norm(A-F)-D) < 1.e-9*(1+D)
    assert norm(np.sqrt(a*b)*np.log(q)) <= 2*D+1.e-9
    assert norm(np.sqrt(a*b)*np.log((b*b/x)/h)) <= 2*D+1.e-9
    assert norm(b*(xi-alpha)) <= cap+1.e-9
    assert norm(b*(xi-beta)) <= cap+1.e-9
    I = np.eye(len(x))
    for target in (alpha,beta):
        left = P@(A/b*(A-F)*beta+a*beta-b*target)
        right = (I-P)@(F/b*(F-A)*alpha+a*alpha-b*target)
        assert norm(left+right-b*(xi-target)) <= 1.e-8*(1+cap)
    return D


def affine(rng):
    # B has orthonormal rows. Choose x,w and vary the dual potential,
    # y and its velocity independently, maintaining affine feasibility.
    n = 12
    for k in range(1,n):
        for _ in range(30):
            B = np.linalg.qr(rng.normal(size=(n,k)))[0].T
            Q = np.eye(n)-B.T@B
            x = np.exp(rng.uniform(-2,2,n))
            b = rng.uniform(1,4,n)
            s = b*b/x
            def move(v,d):
                return v+d*rng.uniform(.001,.9)/norm(d/v,np.inf)
            y = move(x,Q@rng.normal(size=n))
            h = move(s,B.T@rng.normal(size=k))
            dx,dy = Q@rng.normal(size=n),Q@rng.normal(size=n)
            dh = -s*dx/x+B.T@rng.normal(size=k)
            C = B*(x/b)
            P = np.eye(n)-C.T@solve(C@C.T,C)
            verify(x,dx,y,dy,h,dh,b,P)
    print('affine primal-dual pairs', (n-1)*30)


def simplex(rng):
    # Sum x = 1. Solve for the scalar multiplier and differentiate the constraint.
    def center(w,c,dc):
        low = -min(c)
        high = low+sum(w)
        for _ in range(90):
            mid = (low+high)/2
            if sum(w/(mid+c))>1:
                low = mid
            else:
                high = mid
        x = w/(high+c)
        m = x*x/w
        return x, -m*(dc-(m@dc)/sum(m))
    count = 0
    for n in (2,8,32):
        for _ in range(40):
            w = rng.uniform(1,10,n)
            v = w.copy()
            v[0] *= 1+rng.uniform(.001,100)
            c,dc = rng.normal(size=(2,n))*rng.uniform(1,100)
            x,dx = center(w,c,dc)
            y,dy = center(v,c,dc)
            b = np.sqrt(w)
            normal = x/b
            P = np.eye(n)-np.outer(normal,normal)/(normal@normal)
            D = verify(x,dx,y,dy,v/y,-v*dy/y**2,b,P)
            assert np.isclose(D,norm(b-np.sqrt(v)))
            count += 1
    print('two fixed weight centers',count)


if __name__ == '__main__':
    rng = np.random.RandomState(20261213)
    affine(rng)
    simplex(rng)
