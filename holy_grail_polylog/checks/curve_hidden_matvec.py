"""Check continuation and polynomial factor quality with inexact warm starts."""
import numpy as np

from curve_resolvent_frame import grid


def trial(weighted,rng):
    grad = grid(3,weighted,rng)
    n = grad.shape[1]
    eig,W = np.linalg.eigh(grad.T@grad)
    lam,V = eig[1:],W[:,1:]
    proj = V@V.T
    # Independent perturbation in the whitened zero-sum space.
    O = np.linalg.qr(rng.normal(size=(n-1,n-1)))[0]
    root = V/np.sqrt(lam)
    G = root@O@np.diag(rng.uniform(.8,1.25,n-1))@O.T@root.T
    p = int(np.ceil(np.max(np.abs(np.log2(lam)))))+1
    warm = proj
    count,lo,hi,err = 0,1,0,0
    for level in range(-p,p+1):
        t = 2.**level
        C = proj+t*G
        L = (V*(lam/(lam+t)))@V.T
        assert abs(L.sum(axis=0)).max()<1e-11
        assert (L-np.diag(np.diag(L))).max()<1e-9
        # Use a graph factor with redundant coordinates.
        vals,P = np.linalg.eigh(warm)
        F = (P[:,1:]*np.sqrt(vals[1:]))@P[:,1:].T
        A = F@C@F.T
        sig = np.linalg.eigvalsh(A)
        U = 4
        assert sig[1]>=1/U and sig[-1]<=U and abs(sig[0])<1e-9
        I = np.eye(n)
        S = I.copy()
        term = I.copy()
        for j in range(1,10*U**2+1):
            term = (I-A/U)@term*((2*j-1)/(2*j))
            S += term
        B = C@F.T@S/np.sqrt(U)
        R = np.linalg.cholesky(V.T@C@V)
        J = np.linalg.solve(R,V.T@B)
        spectrum = np.linalg.eigvalsh(J@J.T)
        lo,hi = min(lo,spectrum[0]),max(hi,spectrum[-1])
        err = max(err,np.linalg.norm(B.sum(axis=0)))
        assert spectrum[0]>=(1-np.exp(-10))**2-1e-7
        assert spectrum[-1]<=1+1e-7
        # Rescale conductances of a subset of graph edges.
        i,j = np.triu_indices(n,1)
        A2 = np.zeros((n,n))
        A2[i,j] = np.minimum(L[i,j],0)*rng.uniform(.9,1.1,len(i))
        warm = A2+A2.T
        warm -= np.diag(warm.sum(axis=1))
        count += 1
    final = np.linalg.eigvalsh(root.T@(2.**p*L)@root)
    assert final[0]>.5 and final[-1]<1+1e-9
    assert err<1e-6
    print('weighted=%d levels=%d factor_error=%.3g null_error=%.3g final_min=%.5g'
          %(weighted,count,max(1-lo,hi-1),err,final[0]))


if __name__=='__main__':
    rng = np.random.default_rng(2025)
    trial(False,rng)
    trial(True,rng)
