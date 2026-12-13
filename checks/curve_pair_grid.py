"""Dense audit of forward-only primal and dual updates, enlarged parameters."""
from curve_grid import cube
from random_curve import lift,decode


def run(side,seed,repair_stats=None):
    import numpy as np
    n,g = cube(side,seed,True)
    arcs,c = lift(g,0,1)
    c = np.array(c,dtype=float)
    N = len(arcs)
    u = np.array([w for a,b,w in arcs],dtype=float)
    D = np.zeros((n,N))
    for i,(s,t,w) in enumerate(arcs):
        D[s,i],D[t,i] = 1,-1
    rng = np.random.default_rng(seed)
    a = u/2
    y = a.copy()
    grad = np.zeros(N)
    power,r,L = 16,.09,3.
    H = a**-2+(u-a)**-2
    root = np.sqrt(H)
    target = np.zeros(N)
    tau0 = 1/len(g)
    t = 0.
    writes = squared = maxcount = 0
    maxratio = 1.
    peak = 0.
    def fresh():
        G = D/H
        M = np.diag(1/H)-G.T@np.linalg.pinv(G@D.T,rcond=1.e-14)@G
        return (M+M.T)/2
    M = fresh()
    dual_check = np.eye(N)-D.T@np.linalg.pinv(D.T)
    for stage in range(1,10000):
        lam = r/(4*L)
        grad += lam*(grad-tau0*c)
        t += lam*(t+tau0)
        start = root.copy()
        counts = np.zeros(N,dtype=int)
        while True:
            x = root*(y-a)
            err = (grad-target)/root-x
            s = np.hypot(x,L*err)
            m = max(s)
            peak = max(peak,m/r)
            assert m<4*r and min(y)>0 and min(u-y)>0
            if m<=r:
                break
            weights = (s/m)**(power-2)
            weights[s<r/4] = 0
            i = np.searchsorted(weights.cumsum(),rng.random()*weights.sum())
            # Only the chosen coordinate is read at reduced precision.
            tol = r/(1024*L)
            b = a[i]+round(x[i]/tol)*tol/root[i]
            val = target[i]+round(((grad[i]-target[i])/root[i])/tol)*tol*root[i]
            true_g = 1/(u[i]-b)-1/b
            impulse = true_g-val
            col = M[:,i].copy()
            y -= impulse*col
            grad -= impulse*H*col
            grad[i] += impulse
            a[i] = b
            target[i] = true_g
            h = b**-2+(u[i]-b)**-2
            change = h-H[i]
            M -= (change/(1+change*col[i]))*np.outer(col,col)
            H[i],root[i] = h,np.sqrt(h)
            counts[i] += 1
            maxratio = max(maxratio,root[i]/start[i],start[i]/root[i])
            newerr = (grad-target)/root-root*(y-a)
            newerr[i] = err[i]
            assert max(abs(newerr-err))<1.e-8
            writes += 1
            if writes%1024==0:
                M = fresh()
        if repair_stats is not None:
            from curve_pair_restore import repair
            scale = 1<<40
            beta = r/(8192*L)
            # Quantize the observed pair before repair. Only the rounded arrays
            # and the local metric go to the two integer solvers.
            q = np.rint(y*root/beta)*beta/root
            z = np.rint(grad/root/beta)*beta*root
            raw = [int(round(v*scale)) for v in q]
            mid = [int(round(v*scale)) for v in z+t*c]
            width = [int(np.ceil(32*beta*scale/f)) for f in root]
            band = [int(np.ceil(2*beta*scale*f)) for f in root]
            out,den,dual,stats = repair(n,arcs,raw,width,mid,band)
            for j,v in enumerate(stats):
                repair_stats[j] += v
            yy = np.array([v/(scale*den) for v in out])
            gg = np.array([v/scale for v in dual])-t*c
            assert max(abs((yy-y)*root))<=14*beta
            assert max(abs((gg-grad)/root))<=6*beta
            y,grad = yy,gg
            x = root*(y-a)
            assert max(np.hypot(x,L*((grad-target)/root-x)))<=1.25*r
        assert max(abs(D@y))<1.e-6
        assert max(abs(dual_check@(grad+t*c)))<1.e-6
        squared += counts@counts
        maxcount = max(maxcount,max(counts))
        if stage%32==0:
            ans = decode(n,g,0,1,y)
            if ans is not None:
                return side,seed,N,ans[0],stage,writes,squared,maxcount,round(peak,3),round(maxratio,3)
    raise AssertionError('no flow and cut')


if __name__=='__main__':
    print('side seed N flow stages writes sum_sq max_count peak/r max_scale')
    for side in (3,4):
        for seed in (123+side,451):
            print(*run(side,seed))
