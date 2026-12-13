"""Optional dense diagnostic of the signed residual voltage certificate."""
from barrier_grid import simulate,cube
import numpy as np


def test_scale(B,cap,ell,eta,res,s):
    w = s*ell**2/(1+s*ell)
    K = (B*w)@B.T+s*eta*np.eye(len(res))
    try:
        T = np.linalg.inv(np.linalg.cholesky(K))
    except np.linalg.LinAlgError:
        return None
    eig = np.linalg.eigvalsh((T*res)@T.T)
    radius = max(-eig[0],eig[-1])
    if radius>=.75:
        return None
    energy = np.linalg.norm(T@res)
    R = np.linalg.norm(T@B,axis=0)
    return s*np.arcsinh(R*energy/(1-radius))*cap


class Sweep:
    def __init__(self,rounds):
        self.rounds = rounds
        self.stats = np.zeros(9,dtype=int)

    def __call__(self,A,theta,scale,a,prev,x,exact):
        cap = np.max(A,axis=0)
        B = A/cap
        eta = 1/(theta*scale)
        p = prev.copy()
        # The first steps on which the return gradient changes fastest are
        # covered as well. No use of x or exact to choose the predictor.
        for i in range(self.rounds+1):
            g = -A.T@p
            g[-1] += theta*cap[-1]
            t = 2/(2+abs(g)+np.hypot(2,g))
            y = np.where(g<0,t,1-t)
            ell = cap*t*(1-t)/np.hypot(t,1-t)
            res = A@y-eta*p
            L = (B*ell**2)@B.T+eta*np.eye(len(p))
            if i<self.rounds:
                p += np.linalg.solve(L,res)
        # Try a bounded grid of dyadic s around the linear correction.
        d = np.linalg.solve(L,res)
        R = np.linalg.norm(np.linalg.solve(np.linalg.cholesky(L),B),axis=0)
        dec = np.sqrt(max(0,d@res))
        lin = cap*R*dec
        classic = lin/(1-dec) if dec<1 else np.full_like(cap,np.inf)
        offset = max(np.max(abs(d)),1e-16)
        s = 2.**np.ceil(np.log2(offset))
        best = np.full_like(cap,np.inf)
        found = False
        for j in range(-2,19,2):
            u = test_scale(B,cap,ell,eta,res,s*2**j)
            if u is not None:
                best = np.minimum(best,u)
                found = True
                if j>=2:
                    break
        # A star-grounded maximum principle uses the same predictor.
        star = 2*cap*np.max(abs(res))/eta
        width = np.minimum(a,1-a)/64
        def grad(b):
            return 1/(1-b)-1/b
        margin = np.minimum(grad(a+width)-g,g-grad(a-width))
        far = abs(x-a)>=width
        exact_shift = abs(A.T@(exact-p))
        cert = np.minimum(star,best)
        safe = (cert<margin)&(margin>1e-7)
        # Compare with returned floating solutions. The grid solver stops
        # with nonzero residual, so report disagreements instead of hiding them.
        self.stats += [1,found,np.count_nonzero(far),np.count_nonzero(~safe),
                       np.count_nonzero(far&safe),np.count_nonzero(best<margin),
                       np.count_nonzero(star<margin),np.count_nonzero((best<margin)&(classic>=margin)),
                       int(np.max(exact_shift-cert)>1e-5*(1+np.max(abs(g))))]


if __name__=='__main__':
    print('L faces k delta newton steps passed far selected missed spectral_safe star_safe spectral_only_vs_decrement voltage_discrepancies')
    for L in (3,4,5):
        for face in (False,True):
            n,g = cube(L,123+L,face)
            for rounds in (1,2):
                sweep = Sweep(rounds)
                data = simulate(n,g,1/8,visit_potential=sweep)
                print(L,int(face),*data[:2],rounds,*sweep.stats,flush=True)
