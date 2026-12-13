"""Grounding, removal and pair readout on connected and disconnected graphs."""
from random import Random
import numpy as np

from curve_far_run import grid,direct


def check_ground():
    rng = Random(6166)
    singular = 0
    for j in range(60):
        D,_ = grid(3,321+j)
        D = np.vstack((D,-D.sum(axis=0)))
        if j%2:
            D = D[:,np.all(D[:2]==0,axis=0)]
        n,m = D.shape
        h = np.array([2.**rng.randint(-5,5) for _ in range(m)])
        L = (D/h)@D.T
        s,U = np.linalg.eigh(L)
        good = s>1e-9
        singular += (sum(good)<n-1)
        assert np.max(abs(s[~good]))<1e-11
        inv = (U[:,good]/s[good])@U[:,good].T
        ref = np.diag(1/h)-(D/h).T@inv@(D/h)
        I = np.eye(n)
        w = 4*s[-1]
        series = I.copy()
        term = I.copy()
        for _ in range(38):
            term = -(L/w)@term
            series += term
        assert np.linalg.norm((series/w)@(L+w*I)-I)<1e-10
        # A full recomputation here isolates the singular removal identity.
        a = s[good][0]/4
        ext = direct(np.hstack((D,I)),np.r_[h,np.full(n,1/a)])
        A,B,S = ext[:m,:m],ext[:m,m:],ext[m:,m:]
        assert np.linalg.norm(S-a*(I-a*np.linalg.inv(L+a*I)))<1e-9
        v = B.T.copy()
        for _ in range(34):
            v = B.T+(I-S/a)@v
        assert np.linalg.norm(A-B@v/a-ref)<1e-7
        b = D@np.array([rng.uniform(-1,1) for _ in h])
        g = s[good][0]*1e-4
        ans = np.linalg.solve(L+g*I,b)
        error = g*np.linalg.norm(b)/s[good][0]**2
        assert np.linalg.norm(ans-inv@b)<error+1e-7
        u,v = np.flatnonzero(D[:,rng.randrange(m)])
        x = I[:,u]-I[:,v]
        assert abs(x@(inv@x-np.linalg.solve(L+g*I,x)))<2*g/s[good][0]**2+1e-8
    print('ground start removal voltage resistance trials disconnected',60,singular)


if __name__=='__main__':
    check_ground()
