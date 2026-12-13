"""Numerical end-to-end experiment with retained scales and dyadic overwrites."""
import numpy as np
from curve_grid import cube
from random_curve import lift,decode


def run(L,seed):
    rng = np.random.default_rng(seed)
    n,raw = cube(L,seed,True)
    edges,c = lift(raw,0,1)
    N = len(edges)
    D = np.zeros((n,N))
    for i,(u,v,_) in enumerate(edges):
        D[u,i],D[v,i] = 1,-1
    c = np.array(c,dtype=float)
    u = np.array([w for _,_,w in edges],dtype=float)
    y,g = u/2,np.zeros(N)
    delta,rate,p = .16,.10,6
    S = 2.**np.rint(np.log2(np.hypot(1/y,1/(u-y))))
    t = 0.
    ticks = moves = pivots = max_batch = 0
    peak = ratio = err = 0.
    while t<128*N:
        t1 = min(128*N,t+.08*(t+1/len(raw)))
        g += (t1-t)/(t+1/len(raw))*(g-c/len(raw))
        t = t1
        ticks += 1
        b = S*S*y-g
        _,sigma,V = np.linalg.svd(D/S,full_matrices=False)
        V = V[sigma>1.e-13*sigma[0]]
        Q = np.eye(N)-V.T@V
        start = estimate = S*y
        blocks = []
        local = set()
        while True:
            ty = estimate/S
            assert np.min(ty)>0 and np.min(u-ty)>0
            h = np.hypot(1/ty,1/(u-ty))
            r = h/S
            rho = (S*estimate-b+1/ty-1/(u-ty))/(delta*h)
            d = (r-1/r)/4
            z = np.concatenate((rho,d))
            peak = max(peak,abs(z).max())
            ratio = max(ratio,r.max(),(1/r).max())
            if abs(z).max()<=1:
                break
            mass = np.where(abs(z)>=.5,abs(z)**(p-1),0.)
            mass[:N] *= r+1/r
            totals = mass.cumsum()
            j = int(np.searchsorted(totals,rng.random()*totals[-1],side='right'))
            i = j%N
            col = Q[:,i].copy()
            changed = np.zeros(N,dtype=bool)
            old = S*y
            if j<N:
                amplitude = delta*rate*np.sign(rho[i])
                b[i] += S[i]*amplitude
                moves += 1
            else:
                new = 2.**np.rint(np.log2(h[i]))
                s = new/S[i]
                assert s!=1
                a = s*s-1
                denom = 1+a*col[i]
                amplitude = a*S[i]*(ty[i]-y[i])/denom
                b[i] += a*S[i]**2*ty[i]
                Q -= a/denom*np.outer(col,col)
                Q[i,:] *= s
                Q[:,i] *= s
                changed[i] = True
                local.add(i)
                pivots += 1
            y += amplitude*col/S
            g += amplitude*S*col
            g[i] -= amplitude*S[i]
            if j>=N:
                S[i] = new
            # Dense reference supplies endpoint values for the sparse interface.
            length = 1
            while blocks and blocks[-1][0]==length:
                _,old,mask,_ = blocks.pop()
                changed |= mask
                length *= 2
            response = np.where(changed,S*y,S*y-old)
            blocks.append((length,old,changed,np.rint(response*2**24)/2**24))
            estimate = start
            for _,_,mask,val in blocks:
                estimate = np.where(mask,val,estimate+val)
            err = max(err,abs(estimate-S*y).max())
            assert err<2.e-6 and moves+pivots<1000000
        max_batch = max(max_batch,len(local))
        assert abs(D@y).max()<1.e-6
        assert abs(Q@((g+t*c)/S)).max()<1.e-5
        assert abs((S*S*y-g-b)/S).max()<1.e-6
    result = decode(n,raw,0,1,y)
    assert result and pivots
    print(L,N,ticks,moves,pivots,max_batch,round(peak,3),round(ratio,3),
          format(err,'.2g'),result[0],flush=True)


if __name__=='__main__':
    print('L N ticks moves pivots max_distinct peak ratio error flow=cut')
    for L in (3,4,5):
        run(L,L+123)
