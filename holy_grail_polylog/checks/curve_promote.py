"""Start each interval empty. The acceptance and promotion decisions never see a full trace."""
from curve_time import trace,probe
from curve_grid import cube
from curve_influence import schedule
from random_curve import lift,parameters,decode


def advance(rows,x,v,M,dt,probes,initial=None):
    import numpy as np
    N = len(x)
    gaps = np.full(N,np.inf)
    for j,(r,d,_) in enumerate(rows):
        k = r.searchsorted(x[j])
        if k:
            gaps[j] = x[j]-r[k-1]
        if k<len(r):
            gaps[j] = min(gaps[j],r[k]-x[j])
    assert min(gaps)>0
    keep = np.zeros(N,dtype=bool)
    work = tests = rounds = 0
    history = []
    offset = np.zeros(N)
    spent = np.zeros(N)
    elapsed = 0.
    limit = initial
    permanent = []
    while True:
        rounds += 1
        S = np.flatnonzero(keep)
        stops = []
        record = trace(rows,x,v,M,dt-elapsed,S,limit=limit,
                       offset0=offset if initial else None,stops=stops)
        ends,_,_,times,forcing,events = record
        work += len(events)
        def check(k):
            nonlocal tests
            tests += 1
            data = (*record[:3],times[:k],forcing[:k],events)
            upper,_ = probe(M,v,S,data,probes)
            return np.where(keep,0.,spent+upper/gaps)
        hi = len(times)
        risk = check(hi)
        if risk.max()<0.5:
            span = times.sum()
            x1 = x+span*v+M[:,S]@forcing.sum(axis=0)
            assert np.max(abs(x1[S]-ends),initial=0.)<1e-8
            permanent.extend(events)
            elapsed += span
            if not stops:
                if initial:
                    assert work<=2*len(permanent)+initial*len(history)
                return x1,permanent,S,history,rounds,tests,work
            assert limit==len(events)
            limit *= 2
            x = x1
            spent = risk
            for i,k,d in events:
                offset[i] += d
            continue
        lo = 0
        safe = np.where(keep,0.,spent)
        while hi-lo>1:
            mid = (lo+hi)//2
            risk = check(mid)
            if risk.max()<0.5:
                lo,safe = mid,risk
            else:
                hi = mid
        # The bracket is a single affine piece. Interpolate its absolute motion.
        step = abs(times[lo]*v+M[:,S]@forcing[lo])/gaps
        step[keep] = 0.
        theta = 0.
        if safe.max()<0.125:
            keys = step>0
            theta = min(1.,min((0.125-safe[keys])/step[keys]))
        bound = safe+theta*step
        assert 0.125-1e-9<=max(bound)<0.5+1e-10
        add = np.flatnonzero(bound>=1/16)
        assert len(add) and not np.any(keep[add])
        keep[add] = True
        history.append((elapsed+sum(times[:lo])+theta*times[lo],add))
        limit = initial


def grid(L,seed=723,B=64,initial=None):
    import numpy as np
    n,g = cube(L,123+L,True)
    h,c = lift(g,0,1)
    P,K,T = parameters(len(g),sum(w for u,v,w in g))
    N = len(h)
    rng = np.random.default_rng(seed)
    probes = np.random.default_rng(57892)
    D = np.zeros((n,N))
    rows = []
    for i,(a,b,u) in enumerate(h):
        D[a,i],D[b,i] = 1,-1
        rows.append(schedule(u,K,B,rng))
    cap = np.array([u for a,b,u in h],dtype=float)
    center = (1+rng.random((N,B)).mean(axis=1))/cap**2
    all_ids = np.arange(N)

    def state(x):
        H = center.copy()
        for j,(r,d,_) in enumerate(rows):
            k = r.searchsorted(x[j])
            if x[j]<cap[j]/2:
                H[j] += -d[k:][d[k:]<0].sum()
            else:
                H[j] += d[:k][d[:k]>0].sum()
        G = D/H
        M = np.diag(1/H)-G.T@np.linalg.pinv(G@D.T,rcond=1e-14)@G
        M = (M+M.T)/2
        return M,M@(-np.asarray(c))

    x = cap/2
    now,stop = 0.,1/32
    totals = np.zeros(7,dtype=int)
    worst = 0
    while True:
        for end in np.linspace(now,stop,5)[1:]:
            M,v = state(x)
            result = advance(rows,x,v,M,end-now,probes,initial)
            x1,events,S,history,rounds,tests,work = result
            # Only now replay the original full path to audit every promotion.
            exact,_,_,times,forcing,truth = trace(rows,x,v,M,end-now,all_ids)
            assert truth==events and np.max(abs(x1-exact)/cap)<1e-8
            idx = {i for i,k,d in truth}
            assert idx<=set(S)
            dx = abs(times[:,None]*v+forcing@M.T)
            for elapsed,ids in history:
                frac = np.clip((elapsed-np.r_[0,times.cumsum()[:-1]])/times,0,1)
                tv = frac@dx[:,ids]
                for i,motion in zip(ids,tv):
                    assert min(abs(rows[i][0]-x[i]))<=64*motion+1e-10
            totals += [1,len(events),len(idx),len(S),rounds,tests,work]
            worst = max(worst,rounds)
            x,now = x1,end
            assert np.all(np.minimum(x,cap-x)>cap*2**-46)
        if stop>=1:
            res = decode(n,g,0,1,x)
            if res:
                return L,N,res[0],int(stop),*totals,worst
        assert stop<T
        stop *= 2


if __name__=='__main__':
    print('initial L N flow time intervals hits support promoted trials sketches trial_hits max_trials')
    for L in (3,4):
        for initial in (None,16):
            print(initial or 0,*grid(L,initial=initial),flush=True)
