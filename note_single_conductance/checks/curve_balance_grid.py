"""Numerical path-finding experiment. Dense static solves; integer final check."""
import numpy as np
from curve_grid import cube
from random_curve import lift,decode


def schedule(L,seed,step,rounds=3):
    n,raw = cube(L,seed,True)
    edges,c = lift(raw,0,1)
    U = len(raw)
    N = len(c)
    c = np.array(c,dtype=float)
    D = np.zeros((n,N))
    for i,(a,b,w) in enumerate(edges):
        D[a,i],D[b,i] = 1,-1
    u = np.array([w for a,b,w in edges],dtype=float)
    target = 512*N
    slope = lambda x: 1/(u-x)-1/x
    curv = lambda x: 1/(u-x)**2+1/x**2

    def trial(weights):
        # One clock increment, extended quadratics outside a local window.
        y = u/2
        t = 0.
        peak = 0.
        energy = np.zeros(N)
        clocks = iterations = 0
        while t<target:
            nxt = min(target,t+step*(t+1/U))
            h = curv(y)
            radius = np.minimum(y,u-y)/4
            lo,hi = y-radius,y+radius
            a = 1/np.sqrt(weights*h)
            _,s,V = np.linalg.svd(D*a,full_matrices=False)
            V = V[s>1.e-13*s[0]]
            # The scaled projection remains fixed within a trial.
            x = y.copy()
            for _ in range(90):
                clipped = np.clip(x,lo,hi)
                g = weights*(slope(clipped)+curv(clipped)*(x-clipped))+nxt*c
                z = a*g
                b = z-V.T@(V@z)
                iterations += 1
                if np.max(np.abs(b))<5.e-8:
                    break
                x -= .75*a*b
            else:
                raise AssertionError((t,abs(b).max()))
            shift = np.sqrt(h)*(x-y)
            peak = max(peak,np.max(np.abs(shift)))
            energy += shift**2
            clocks += 1
            if np.max(np.abs(shift))>=.25:
                return False,energy,peak,clocks,iterations,None
            t,y = nxt,x
        assert abs(D@y).max()<1.e-6
        result = decode(n,raw,0,1,y)
        assert result
        return True,energy,peak,clocks,iterations,result[0]

    w = np.ones(N)
    for r in range(rounds):
        ok,e,peak,count,it,f = trial(w)
        print(L,N,r,count,it,round(sum(w)/N,4),round(peak,5),
              round(e.max(),5),ok,f,flush=True)
        # Experimental aggregate; the theorem uses a more conservative clock.
        add = w*e
        w = 1+add/max(.25,2*sum(add)/N)
        assert sum(w)<=2*N


if __name__=='__main__':
    print('L arcs iteration clocks static_steps mass_ratio peak peak_energy complete flow=cut')
    for L in (3,4):
        schedule(L,L+123,.04)
