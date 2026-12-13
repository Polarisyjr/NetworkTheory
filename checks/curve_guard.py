"""A fixed time window, projected columns and a reusable signed bucket decoder."""
from curve_grid import cube
from curve_influence import schedule
from curve_time import trace
from random_curve import lift,parameters,decode


def hash_rows(n,k,rng):
    import numpy as np
    w = 8*k
    index = np.arange(n)
    coding = 2*((index>>np.arange((n-1).bit_length())[:,None])&1)-1
    rows = []
    for j in range(7):
        bucket = np.zeros((w,n))
        bucket[rng.integers(w,size=n),index] = 2*rng.integers(2,size=n)-1
        bucket = bucket[bucket.any(axis=1)]
        rows.append(bucket[:,None,:]*np.vstack((np.ones(n),coding)))
    return np.vstack(rows)


def recover(data,n):
    import numpy as np
    width = (n-1).bit_length()
    rows = data.reshape(-1,width+1)
    heavy = rows[abs(rows[:,0])>=.5]
    out = ((heavy[:,1:]*heavy[:,0:1])>0)@(1<<np.arange(width))
    return np.unique(out[out<n])


def window(rows,x0,v0,M,end,rng):
    import numpy as np
    n = len(x0)
    low,high = [],[]
    for i,(r,d,_) in enumerate(rows):
        j = r.searchsorted(x0[i])
        low.append(r[j-1] if j else -np.inf)
        high.append(r[j] if j<len(r) else np.inf)
    low,high = np.array(low),np.array(high)
    gaps = np.minimum(high-x0,x0-low)
    assert min(gaps)>0
    def project(C):
        B = C/gaps
        return B@v0,np.asfortranarray(B@M),np.asfortranarray(B)
    norm = project(rng.normal(size=(48,n))/48**.5)
    buckets = {}
    k = 1
    S = np.array([],dtype=int)
    used = np.zeros(n,dtype=bool)
    x,v,offset,force = (np.zeros(0) for _ in range(4))
    A = np.zeros((0,0))
    now = 0.
    events = []
    promoted = guards = tested = increases = 0
    def evaluate(sk,h):
        # At each query use only the columns indexed by S. Subtract known rows.
        u,F,B = sk
        return (now+h)*u+F[:,S]@(force-h*dv)-B[:,S]@(x-x0[S]+h*v)
    while now<end:
        dv = offset*v
        best = end-now
        local = None
        if len(S):
            with np.errstate(divide='ignore',invalid='ignore'):
                gap = np.where(v==0,np.inf,(np.where(v>0,high[S],low[S])-x)/v)
            j = int(gap.argmin())
            assert gap[j]>0
            if gap[j]<best:
                best,local = gap[j],j
        hit = None
        if len(S)<n:
            p = evaluate(norm,0.)
            u,F,B = norm
            q = u-F[:,S]@dv-B[:,S]@v
            while True:
                guards += 1
                if p@p>=k:
                    k *= 2
                    increases += 1
                    continue
                h = best
                clip = (p+h*q)@(p+h*q)>k
                if clip:
                    half = p@q
                    disc = (half*half+(q@q)*(k-p@p))**.5
                    h = (k-p@p)/(half+disc) if half>0 else (disc-half)/(q@q)
                if k not in buckets:
                    codes = hash_rows(n,k,rng)
                    buckets[k] = project(codes[:,0,:]),project(codes.reshape(-1,n))
                totals,encoded = buckets[k]
                # Only read the signed bit rows of buckets that could contain a hit.
                ids = np.flatnonzero(abs(evaluate(totals,h))>=.5)
                width = 1+(n-1).bit_length()
                take = (width*ids[:,None]+np.arange(width)).ravel()
                u,F,B = encoded
                ij = np.ix_(take,S)
                data = (now+h)*u[take]+F[ij]@(force-h*dv)-B[ij]@(x-x0[S]+h*v)
                C = recover(data,n)
                C = C[~used[C]]
                tested += len(C)
                if len(C):
                    X = x0[C]+now*v0[C]+M[np.ix_(C,S)]@force
                    V = v0[C]-M[np.ix_(C,S)]@dv
                    with np.errstate(divide='ignore',invalid='ignore'):
                        times = np.where(V==0,np.inf,(x0[C]+np.sign(V)*gaps[C]-X)/V)
                    z = times.argmin()
                    assert times[z]>0
                    if times[z]<=h*(1+1e-11) and times[z]<best:
                        best = times[z]
                        hit = C[z],X[z],V[z]
                        break
                if not clip:
                    break
                k *= 2
                increases += 1
                assert k<=8*n
        if hit is not None:
            # Add the new principal row at current curvature, then flip it below.
            i,X,V = hit
            col = M[S,i]-A@(offset*M[S,i])
            diag = M[i,i]-M[i,S]@(offset*col)
            A = np.block([[A,col[:,None]],[col[None,:],np.array([[diag]])]])
            local = len(S)
            S = np.append(S,i)
            used[i] = True
            x,v = np.append(x,X),np.append(v,V)
            force,offset,dv = np.append(force,0.),np.append(offset,0.),np.append(dv,0.)
            promoted += 1
        x += best*v
        force -= best*dv
        now += best
        if local is None:
            break
        j = local
        i = S[j]
        r,d,_ = rows[i]
        sign = 1 if v[j]>0 else -1
        threshold = high[i] if sign==1 else low[i]
        if hit is not None and ((sign>0 and high[i]-x0[i]>gaps[i]) or
                                (sign<0 and x0[i]-low[i]>gaps[i])):
            continue
        z = r.searchsorted(threshold)
        x[j] = threshold
        nxt = z+int(sign>0)
        low[i] = r[nxt-1] if nxt else -np.inf
        high[i] = r[nxt] if nxt<len(r) else np.inf
        change = sign*d[z]
        events.append((i,z,change))
        offset[j] += change
        col = A[:,j].copy()
        factor = change/(1+change*col[j])
        v -= factor*v[j]*col
        A -= factor*np.outer(col,col)
    full = x0+end*v0+M[:,S]@force
    assert np.max(abs(full[S]-x),initial=0.)<1e-6
    return full,events,[1,len(events),promoted,guards,tested,k,increases]


def grid(L,B=64,seed=723):
    import numpy as np
    n,g = cube(L,123+L,True)
    h,c = lift(g,0,1)
    P,K,T = parameters(len(g),sum(w for u,v,w in g))
    N = len(h)
    rng = np.random.default_rng(seed)
    sketches = np.random.default_rng(893557)
    D = np.zeros((n,N))
    rows = []
    for i,(a,b,u) in enumerate(h):
        D[a,i],D[b,i] = 1,-1
        rows.append(schedule(u,K,B,rng))
    cap = np.array([u for a,b,u in h],dtype=float)
    center = (1+rng.random((N,B)).mean(axis=1))/cap**2
    x = cap/2
    now,stop = 0.,1/32
    total = np.zeros(7,dtype=int)
    maxk = 0
    while True:
        for end in np.linspace(now,stop,9)[1:]:
            H = center.copy()
            for j,(r,d,_) in enumerate(rows):
                k = r.searchsorted(x[j])
                H[j] += abs(d[k:][d[k:]<0]).sum()+d[:k][d[:k]>0].sum()
            G = D/H
            M = np.diag(1/H)-G.T@np.linalg.pinv(G@D.T,rcond=1e-14)@G
            M = (M+M.T)/2
            v = M@(-np.asarray(c))
            x1,events,stats = window(rows,x,v,M,end-now,sketches)
            # Full trace only after all decisions have been made.
            truth,_,_,times,forcing,ref = trace(rows,x,v,M,end-now,np.arange(N))
            assert events==ref and max(abs(x1-truth)/cap)<1e-7
            assert min(np.minimum(x1,cap-x1)/cap)>2**-46
            x,now = x1,end
            total += stats
            maxk = max(maxk,stats[-2])
        if stop>=1:
            res = decode(n,g,0,1,x)
            if res:
                return L,N,res[0],int(stop),*total,maxk
        assert stop<T
        stop *= 2


if __name__=='__main__':
    print('L N flow time windows events support queries decoded sum_k doubles max_k')
    for L in (3,4):
        print(*grid(L),flush=True)
