"""Dense diagnostic. Audit an entire accepted interval against event replay."""
from curve_grid import cube
from curve_influence import schedule
from random_curve import lift,parameters,decode


def run(L,seed=723,B=512,gamma=0.125):
    import numpy as np
    n,g = cube(L,123+L,True)
    h,c = lift(g,0,1)
    U = sum(w for u,v,w in g)
    P,K,T = parameters(len(g),U)
    N = len(h)
    rng = np.random.default_rng(seed)
    D = np.zeros((n,N))
    rows = []
    cap = np.array([u for a,b,u in h],dtype=float)
    for i,(a,b,u) in enumerate(h):
        D[a,i],D[b,i] = 1,-1
        rows.append(schedule(u,K,B,rng))
    x = cap/2
    H = (1+rng.random((N,B)).mean(axis=1))/cap**2
    G = D/H
    M = np.diag(1/H)-G.T@np.linalg.pinv(G@D.T,rcond=1e-14)@G
    M = (M+M.T)/2
    v = M@(-np.asarray(c))
    idx = np.array([j for r,d,j in rows])
    low = np.array([r[j-1] for r,d,j in rows])
    high = np.array([r[j] for r,d,j in rows])
    now = 0.
    nodes = accepted = events = largest = candidates = total = off = 0
    errors = []
    final_prediction = [None]
    def visit(end,depth):
        nonlocal x,v,H,M,now,nodes,accepted,events,largest,candidates,total,off
        assert depth<=60 and now<end
        nodes += 1
        dt = end-now
        root = np.sqrt(H)
        R = gamma*np.abs(M)*root[:,None]*root
        A = np.linalg.solve(np.eye(N)-R,np.abs(v)*root)/root
        assert min(A)>-1e-11 and np.all(A>=np.abs(v)-1e-11)
        # Check the nonnegative envelope matrix has spectral radius below one.
        assert np.linalg.solve(np.eye(N)-R,np.ones(N)).min()>=1-1e-10
        left,right = x-dt*A,x+dt*A
        a,b = [],[]
        weight = []
        for i,(r,d,_) in enumerate(rows):
            lo,hi = r.searchsorted(left[i]),r.searchsorted(right[i],'right')
            a.append(lo)
            b.append(hi)
            weight.append(abs(d[lo:hi]).sum())
            total += hi-lo
        if np.max(weight/H)>gamma+1e-12:
            visit(now+dt/2,depth+1)
            visit(end,depth+1)
            return
        accepted += 1
        assert np.all(np.minimum(left,cap-right)>cap*2**-47)
        ids,knots,jump = [],[],[]
        for i,(r,d,_) in enumerate(rows):
            ids.extend([i]*(b[i]-a[i]))
            knots.extend(r[a[i]:b[i]]-x[i])
            jump.extend(d[a[i]:b[i]])
        ids = np.asarray(ids,dtype=int)
        knots,jump = np.asarray(knots),np.asarray(jump)
        candidates += len(ids)
        # Batch endpoint solve, no event order, all candidate corrections summed.
        w = dt*v
        for _ in range(20):
            residual = jump*np.maximum(0,np.sign(knots)*(w[ids]-knots))
            new = dt*v-M@np.bincount(ids,residual,minlength=N)
            if max(abs(new-w)*root)<1e-12:
                w = new
                break
            w = new
        predicted = x+w
        final_prediction[0] = predicted
        prev = events
        while now<end:
            with np.errstate(divide='ignore',invalid='ignore'):
                gap = np.where(v==0,np.inf,(np.where(v>0,high,low)-x)/v)
            i = int(gap.argmin())
            assert gap[i]>0
            stop = min(now+gap[i],end)
            x += (stop-now)*v
            now = stop
            assert np.all(x>=left-1e-9*cap) and np.all(x<=right+1e-9*cap)
            if now==end:
                break
            events += 1
            r,d,j0 = rows[i]
            direction = 1 if v[i]>0 else -1
            j = idx[i]-(direction<0)
            assert a[i]<=j<b[i]
            x[i] = r[j]
            change = direction*d[j]
            off += int(change<0)
            idx[i] += direction
            low[i],high[i] = r[idx[i]-1],r[idx[i]]
            col = M[:,i].copy()
            factor = change/(1+change*col[i])
            v -= factor*v[i]*col
            H[i] += change
            M -= factor*np.outer(col,col)
        largest = max(largest,events-prev)
        errors.append(max(abs(predicted-x)*root))
        assert errors[-1]<1e-7
    end = 1.
    while True:
        visit(end,0)
        result = decode(n,g,0,1,x)
        if result:
            assert decode(n,g,0,1,final_prediction[0])[0]==result[0]
            return L,N,B,result[0],int(end),events,off,nodes,accepted,largest,candidates,total
        assert end<T
        end = min(2*end,T)


if __name__=='__main__':
    print('L N B flow time hits deactivations nodes accepted max_hits candidates all_candidates')
    for L in (3,4):
        print(*run(L),flush=True)
