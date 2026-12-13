"""Check the six-group certificate directly and through small Gram matrices."""
from math import isqrt
import numpy as np

from test_curve_balance_fold import grid
from curve_balance_fold import project
from random_curve import lift


def test(side):
    n,raw = grid(side)
    N = 2*(len(raw)+1)
    B = 1024*side**2*(1+isqrt(2*N))
    raw = [(i,j,B+1+k%side**2 if k<side**3 else B)
           for k,(i,j,_) in enumerate(raw)]
    edges,c = lift(raw,0,1)
    g = project(n,edges,[u*t for (_,_,u),t in zip(edges,c)])
    assert len(set(map(abs,g[:side**3])))==side**2
    groups = [0]*side**3+[1]*(len(raw)-side**3)+[2]
    groups += [i+3 for i in groups]
    F = np.eye(6)[groups]
    u = np.array([w for _,_,w in edges],float)
    D = np.zeros((n,N))
    for k,(i,j,_) in enumerate(edges):
        D[i,k],D[j,k] = 1,-1
    size = F.sum(axis=0)
    w = 1+N/(6*size)
    C = np.column_stack((u*c,F))
    H = D*u
    A = H[0]@F
    cost = C[:,0]@F
    assert np.all(H[2:]@F == 0)
    # The first lifted potential spans the equidistant slice potentials.
    _,s,vt = np.linalg.svd(H,full_matrices=False)
    vt = vt[s>1.e-12*s[0]]
    L = vt.T@(vt@C)
    M = np.column_stack((C,L))
    grams = [M[f!=0].T@M[f!=0] for f in F.T]
    peak = maxdiff = 0
    for tau in [0.01,0.1,1.,10.,100.]:
        t = tau/B
        lo,hi = -5*side*t,5*side*t
        for _ in range(85):
            p = (lo+hi)/2
            r = (p*A-t*cost)/(size*w)
            v = r/(4+2*np.sqrt(4+r*r))
            if A@v>0:
                hi = p
            else:
                lo = p
        assert abs(A@v)/sum(abs(A))<1.e-12
        theta = np.r_[t,w*r]
        scale = (A@(F.T@(C@theta)))/(A@(F.T@L[:,0]))
        b = np.r_[scale,np.zeros(6)]
        res = C@theta-L@b
        assert np.max(abs(F.T@res)/size)<1.e-8
        curvature = w*((.5-v)**-2+(.5+v)**-2)
        norm2 = (res*res)@(1/(F@curvature))
        assert 0<=norm2<=(1./1024)**2
        coeff = np.r_[theta,-b]
        gram2 = coeff@sum(g/h for g,h in zip(grams,curvature))@coeff
        maxdiff = max(maxdiff,abs(gram2-norm2))
        peak = max(peak,np.sqrt(norm2))
    assert peak>1.e-6 and maxdiff<1.e-9
    print('grid, distinct axial rates, groups, peak residual, Gram error',
          side,side**2,6,peak,maxdiff)


if __name__=='__main__':
    for side in (3,4,5):
        test(side)
