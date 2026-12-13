"""Dense projection reference for the dyadic history. Relaxed parameters."""
import numpy as np
from curve_joint import History
from curve_grid import cube
from random_curve import lift,decode


def run(L,seed):
    n,raw = cube(L,seed,True)
    edges,c = lift(raw,0,1)
    c = np.array(c,dtype=float)
    N = len(edges)
    u = np.array([w for a,b,w in edges],dtype=float)
    D = np.zeros((n,N))
    for i,(a,b,w) in enumerate(edges):
        D[a,i],D[b,i] = 1,-1
    y,g = u/2,np.zeros(N)
    t = 0.
    rng = np.random.default_rng(seed)
    delta,rate,power = .16,.12,6
    phases = steps = uphill = 0
    drift = peak = inp = err = 0.
    def read():
        h = np.hypot(1/y,1/(u-y))
        return h,(g+1/y-1/(u-y))/(delta*h)
    while t<128*N:
        nt = min(128*N,t+.08*(t+1/len(raw)))
        g += (nt-t)/(t+1/len(raw))*(g-c/len(raw))
        t = nt
        phases += 1
        S = read()[0]
        A = D/S
        # Factor the incidence matrix directly to avoid squaring conditioning.
        _,sigma,V = np.linalg.svd(A,full_matrices=False)
        V = V[sigma>1.e-13*sigma[0]]
        Q = np.eye(N)-V.T@V
        def oracle(x):
            result = np.zeros(N)
            for j,v in x.items():
                result += Q[:,j]*v
            result = np.rint(result*2**24)*2**-24
            return dict(zip(np.flatnonzero(result).tolist(),result[result!=0].tolist()))
        hist = History(oracle)
        y0,g0 = y.copy(),g.copy()
        X = np.zeros(N)
        while True:
            h,x = read()
            peak = max(peak,abs(x).max())
            r = h/S
            B = max(r.max(),(1/r).max())
            drift = max(drift,B)
            if abs(x).max()<=1:
                break
            z = x**(power-1)
            w = (r+1/r)*z
            total = abs(w).cumsum()
            i = int(np.searchsorted(total,rng.random()*total[-1],side='right'))
            a = np.sign(w[i])*delta*rate/B
            X[i] += a
            for j in hist.add(i,a):
                y[j] = y0[j]+hist.flow[j]/S[j]
                g[j] = g0[j]+hist.dual[j]*S[j]
            assert min(y)>0 and min(u-y)>0
            steps += 1
            assert steps<800000
            uphill += sum(read()[1]**power)>x@z
        exact = Q@X
        err = max(err,abs(S*(y-y0)-exact).max(),abs((g-g0)/S-exact+X).max())
        inp = max(inp,hist.peak)
        y = y0+exact/S
        g = g0+(exact-X)*S
        assert abs(D@y).max()<1.e-6
        assert abs(Q@((g+t*c)/S)).max()<1.e-5,(phases,t,abs(Q@((g+t*c)/S)).max())
    result = decode(n,raw,0,1,y)
    assert result and err<1.e-6
    print(L,N,phases,steps,uphill,round(peak,3),round(drift,3),
          round(inp,3),format(err,'.2g'),result[0],flush=True)


if __name__=='__main__':
    print('L N phases steps uphill peak drift block_input output_error flow=cut')
    for L in (3,4,5):
        run(L,123+L)
