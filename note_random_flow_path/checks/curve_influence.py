"""Numerical diagnostics for the replicated barrier. Requires NumPy.
Only the final integral flow and cut are certified. Not a fast solver.
"""
from curve_grid import cube
from random_curve import lift,parameters,decode


def schedule(cap,K,B,rng):
    import numpy as np
    # k>48 cannot be resolved reliably near the upper end in binary64.
    # The run must stop before any omitted band can become relevant.
    k = np.arange(3,min(K,48)+1)[:,None]
    def side():
        keep = rng.integers(8,size=(len(k),B))>0
        assert min(keep.sum(axis=1))>=B//2
        w = np.ldexp(float(cap),-k)
        r = (w*(1+rng.random(keep.shape)))[keep]
        h = np.broadcast_to(1/(B*w*w),keep.shape)[keep]
        order = r.argsort()
        return r[order],h[order]
    a,b = side()
    c,d = side()
    return np.r_[a,cap-c[::-1]],np.r_[-b,d[::-1]],len(a)


def run(L,faces,seed=723):
    import numpy as np
    n,g = cube(L,123+L,faces)
    h,c = lift(g,0,1)
    U = sum(w for u,v,w in g)
    P,K,T = parameters(len(g),U)
    B = 16*P
    N = len(h)
    D = np.zeros((n,N))
    rng = np.random.default_rng(seed)
    rows = []
    for i,(a,b,u) in enumerate(h):
        D[a,i],D[b,i] = 1,-1
        rows.append(schedule(u,K,B,rng))
    cap = np.array([u for a,b,u in h],dtype=float)
    x = cap/2
    H = 1/cap**2
    G = D/H
    M = np.diag(1/H)-G.T@np.linalg.pinv(G@D.T,rcond=1e-14)@G
    M = (M+M.T)*.5
    v = M@(-np.asarray(c))
    idx = [j for r,d,j in rows]
    low = np.array([r[j-1] for r,d,j in rows])
    high = np.array([r[j] for r,d,j in rows])
    now,trial = 0.,1.
    leave = pairs = 0
    norm = rel = weighted = energy = 0.
    for step in range(200*B*N):
        with np.errstate(divide='ignore',invalid='ignore'):
            dt = np.where(v==0,np.inf,(np.where(v>0,high,low)-x)/v)
        i = int(dt.argmin())
        stop = min(now+dt[i],T)
        assert now<stop
        while trial<=stop:
            z = x+(trial-now)*v
            assert np.all(np.minimum(z,cap-z)>cap*2**-47)
            ans = decode(n,g,0,1,z)
            if ans is not None:
                return (L,int(faces),N,B,ans[0],step,leave,pairs,
                        *[round(t,5) for t in (norm,rel,weighted,energy)],int(trial))
            assert trial<T
            trial = min(T,trial*2)
        energy += (stop-now)*(.5*(stop+now)+1/U)*np.dot(H,v*v)
        assert energy<=4*N*K
        x += (stop-now)*v
        now = stop
        direction = 1 if v[i]>0 else -1
        r,d,j0 = rows[i]
        j = idx[i]-(direction<0)
        x[i] = r[j]
        assert min(x[i],cap[i]-x[i])>cap[i]*2**-47
        change = direction*d[j]
        idx[i] += direction
        assert 0<idx[i]<len(r)
        low[i],high[i] = r[idx[i]-1],r[idx[i]]
        col = M[:,i].copy()
        den = 1+change*col[i]
        assert den>0
        new = v-(change*v[i]/den)*col
        # The reference side is always the one with the term absent.
        if change<0:
            leave += 1
            H[i] += change
            off = new
            off_col = col/den
        else:
            off = v
            off_col = col
        root = np.sqrt(H)
        q = abs(change)/H[i]
        assert q<=64/B+1e-8
        Q = root*off_col*root[i]
        R = q*np.abs(Q)/(1+q*Q[i])
        y = root*off
        jump = root*(new-v)
        assert np.max(np.abs(np.abs(jump)-R*abs(y[i])))<1e-9*(1+abs(y[i]))
        tau = now+1/U
        norm += tau*np.linalg.norm(jump)
        rel += R.sum()
        A = R*(1+tau*np.abs(y))
        weighted += A.sum()
        pairs += np.count_nonzero(A>=1e-3)
        if change>0:
            H[i] += change
        v = new
        M -= (change/den)*np.outer(col,col)
        if step%2048==0:
            assert np.max(np.abs(D@v))<1e-6
            assert np.max(np.abs(D@x))<1e-6
            assert np.max(np.abs(M@c+v))<1e-6
    raise ArithmeticError('no certified solution')


if __name__=='__main__':
    print('L faces N B flow switches off pairs_1e-3 jump relative weighted energy_before_last_switch time')
    for L,faces in [(2,False),(3,True),(3,False),(4,True)]:
        print(*run(L,faces),flush=True)
