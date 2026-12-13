"""Floating-point stress test for endpoint merges. Direct, deliberately dense oracle."""
from curve_grid import cube
from curve_time import trace
from random_curve import lift,decode


def run(L):
    import numpy as np
    n,g = cube(L,123+L,True)
    h,c = lift(g,0,1)
    N = len(h)
    rng = np.random.default_rng(451)
    D = np.zeros((n,N))
    cap = np.array([u for a,b,u in h],dtype=float)
    H = (1+rng.random(N))/cap**2
    start = cap/2
    rows = []
    for i,(a,b,u) in enumerate(h):
        D[a,i],D[b,i] = 1,-1
        w = np.ldexp(float(u),-np.arange(3,31))
        r = np.r_[(w*(1+rng.random(len(w))))[::-1],u-w*(1+rng.random(len(w)))]
        rows.append((r,np.r_[-1/w[::-1]**2,1/w**2],len(w)))
    lo = np.array([r[j-1] for r,d,j in rows])
    hi = np.array([r[j] for r,d,j in rows])
    G = D/H
    M = np.diag(1/H)-G.T@np.linalg.pinv(G@D.T,rcond=1e-14)@G
    M = (M+M.T)/2
    v = M@(-np.asarray(c))
    gap = np.minimum(start-lo,hi-start)
    state = np.zeros(N,dtype=int)
    touched0 = np.zeros(N,dtype=bool)
    events = []
    # Conservative window acceptance and lazy refresh in the reduced test.
    tol = 1/64
    stats = [0]*6
    def visit(x,dt,depth):
        nonlocal v,M,gap
        stats[0] += 1
        a = np.minimum(x-lo,hi-x)
        assert np.all((a>=gap/2)&(a<=2*gap))
        normalized = dt*v/gap
        if normalized@normalized<1/16:
            end = x+dt*v
            touched = touched0.copy()
            diff = dt*v
        elif depth<34:
            stats[1] += 1
            marker = len(events)
            mid,A = visit(x,dt/2,depth+1)
            end,B = visit(mid,dt/2,depth+1)
            touched = A|B
            if len(events)>marker:
                # Difference load only uses rows with a change of coefficients.
                load = -dt*np.asarray(c,dtype=float)
                for i,j,z in events[marker:]:
                    load[i] += z*(rows[i][0][j]-x[i])
                diff = M@load
                assert max(abs(diff-(end-x))/cap)<1e-7
                stats[2] += 1
            else:
                diff = dt*v
        else:
            # Accelerated terminal test. Directly locate the single near row.
            i = int(abs(normalized).argmax())
            touched = touched0.copy()
            touched[i] = True
            r,d,j0 = rows[i]
            direction = 1 if v[i]>0 else -1
            z = hi[i] if direction==1 else lo[i]
            when = (z-x[i])/v[i]
            assert when>0
            if when<dt:
                j = r.searchsorted(z)
                jump = direction*d[j]
                events.append((i,j,jump))
                end = x+when*v
                col = M[:,i].copy()
                factor = jump/(1+jump*col[i])
                v -= factor*v[i]*col
                M -= factor*np.outer(col,col)
                H[i] += jump
                state[i] += direction
                hi[i] = r[j0+state[i]]
                lo[i] = r[j0+state[i]-1]
                end += (dt-when)*v
            else:
                end = x+dt*v
            diff = end-x
        assert np.all((end>lo)&(end<hi))
        # Evaluate all range sums together for this dense diagnostic. At exact
        # precision thresholding leaves gives the same set as pruning subtrees.
        ratio = abs(diff)/gap
        new = (ratio>tol)&~touched
        stats[3] += int(new.sum())
        touched |= new
        gap[touched] = np.minimum(end-lo,hi-end)[touched]
        stats[4] += int(touched.sum())
        stats[5] += int((~touched).sum())
        return end,touched

    t,stop = 0.,1.
    while True:
        ref,_,_,_,_,truth = trace(rows,start,v,M,stop-t,np.arange(N))
        at = len(events)
        start,_ = visit(start,stop-t,0)
        assert truth==events[at:] and max(abs(start-ref)/cap)<1e-7
        result = decode(n,g,0,1,start)
        if result:
            return L,N,result[0],int(stop),len(events),*stats
        t,stop = stop,2*stop
        assert t<1024


if __name__=='__main__':
    print('L N flow time hits windows splits difference_checks new writes stale')
    for L in (3,4):
        print(*run(L),flush=True)
