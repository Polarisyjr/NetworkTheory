"""Temporal Cauchy probes on unit face grids. Oracle support is for diagnostics."""
from curve_grid import cube
from curve_influence import schedule
from random_curve import lift,parameters,decode


def trace(rows,x0,v0,M,dt,S,*,limit=None,offset0=None,stops=None):
    """Only the projected submatrix on S and the affine motion are used."""
    import numpy as np
    x,v = x0[S].copy(),v0[S].copy()
    A = M[np.ix_(S,S)].copy()
    idx = [rows[i][0].searchsorted(z) for i,z in zip(S,x)]
    low = np.full(len(S),-np.inf)
    high = -low
    def bounds(j):
        r = rows[S[j]][0]
        low[j] = r[idx[j]-1] if idx[j] else -np.inf
        high[j] = r[idx[j]] if idx[j]<len(r) else np.inf
    for j in range(len(S)):
        bounds(j)
    offset = np.zeros(len(S))
    if offset0 is not None:
        offset = offset0[S].copy()
        Z = np.eye(len(S))+A*offset
        v = np.linalg.solve(Z,v)
        A = np.linalg.solve(Z,A)
    times,forcing,events = [],[],[]
    while True:
        if len(S):
            with np.errstate(divide='ignore',invalid='ignore'):
                gap = np.where(v==0,np.inf,(np.where(v>0,high,low)-x)/v)
            j = int(gap.argmin())
            assert gap[j]>0
        step = min(dt,gap[j]) if len(S) else dt
        if limit==len(events) and step<dt:
            # End inside the next affine piece to make restart unambiguous.
            dt = step = step/2
            if stops is not None:
                stops.append(True)
        times.append(step)
        forcing.append(-offset*v*step)
        x += v*step
        dt -= step
        if not dt:
            break
        r,d,_ = rows[S[j]]
        direction = 1 if v[j]>0 else -1
        k = idx[j]-(direction<0)
        x[j] = r[k]
        change = direction*d[k]
        idx[j] += direction
        bounds(j)
        events.append((S[j],k,change))
        offset[j] += change
        col = A[:,j].copy()
        factor = change/(1+change*col[j])
        v -= factor*v[j]*col
        A -= factor*np.outer(col,col)
    return x,v,A,np.array(times),np.array(forcing),events


def probe(M,v,S,record,rng):
    import numpy as np
    _,_,_,times,forcing,_ = record
    # In the algorithm the projections are applied after the time aggregation.
    weights = rng.standard_cauchy((257,len(times)))
    data = (weights@times)[:,None]*v+(weights@forcing)@M[:,S].T
    upper = 2*np.median(abs(data),axis=0)
    # Independent dense replay used only to audit the sketch.
    dx = times[:,None]*v+forcing@M[:,S].T
    variation = np.sum(abs(dx),axis=0)
    assert np.all(upper+1e-10>=variation) and np.all(upper<=4*variation+1e-10)
    return upper,dx


def grid(L,seed=723,B=64):
    import numpy as np
    n,g = cube(L,123+L,True)
    h,c = lift(g,0,1)
    P,K,T = parameters(len(g),sum(w for u,v,w in g))
    N = len(h)
    rng = np.random.default_rng(seed)
    probes = np.random.default_rng(11538)
    D = np.zeros((n,N))
    rows = []
    for i,(a,b,u) in enumerate(h):
        D[a,i],D[b,i] = 1,-1
        rows.append(schedule(u,K,B,rng))
    cap = np.array([u for a,b,u in h],dtype=float)
    x = cap/2
    H = (1+rng.random((N,B)).mean(axis=1))/cap**2
    G = D/H
    M = np.diag(1/H)-G.T@np.linalg.pinv(G@D.T,rcond=1e-14)@G
    M = (M+M.T)/2
    v = M@(-np.asarray(c))
    all_ids = np.arange(N)
    intervals = hits = active = candidates = removed = nonmonotone = 0
    now,stop = 0.,1/32
    while True:
        for end in np.linspace(now,stop,9)[1:]:
            intervals += 1
            full = trace(rows,x,v,M,end-now,all_ids)
            exact,velocity,inverse,times,_,events = full
            S = np.array(sorted(set(i for i,k,d in events)),dtype=int)
            active += len(S)
            hits += len(events)
            small = trace(rows,x,v,M,end-now,S)
            assert small[-1]==events
            upper,dx = probe(M,v,S,small,probes)
            assert np.max(abs(x+dx.sum(axis=0)-exact)/cap)<1e-8
            assert np.all(np.minimum(exact,cap-exact)>cap*2**-46)
            rev = (dx.min(axis=0)<-1e-12)&(dx.max(axis=0)>1e-12)
            nonmonotone += int(rev.sum())
            for i,k,d in events:
                assert abs(rows[i][0][k]-x[i])<=upper[i]+1e-10
            for i,(r,_,_) in enumerate(rows):
                candidates += r.searchsorted(x[i]+upper[i],'right')-r.searchsorted(x[i]-upper[i])
            if len(S):
                # Freeze one whole coordinate. Check the first actual missed crossing.
                omit = events[len(events)//2][0]
                j,k,_ = next(e for e in events if e[0]==omit)
                part = S[S!=omit]
                broken = trace(rows,x,v,M,end-now,part)
                alert,_ = probe(M,v,part,broken,probes)
                assert abs(rows[j][0][k]-x[j])<=alert[j]+1e-10
                removed += 1
            x,v,M = exact,velocity,inverse
            now = end
        if stop>=1:
            res = decode(n,g,0,1,x)
            if res:
                return (L,N,B,res[0],int(stop),intervals,hits,active,candidates,
                        nonmonotone,removed)
        assert stop<T
        stop *= 2


if __name__=='__main__':
    print('L N B flow time intervals hits support candidates reversals omissions_detected')
    for L in (3,4,5):
        print(*grid(L),flush=True)
