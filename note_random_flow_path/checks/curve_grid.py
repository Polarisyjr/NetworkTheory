"""Separate NumPy stress run. Event counts are numerical; certificates exact."""
from bisect import bisect_left
from itertools import product
from random import Random
from random_curve import lift,knots,parameters,decode


def cube(L,seed,faces=True):
    """A directed unit subgraph, optionally identifying each terminal face."""
    rng = Random(seed)
    sites = list(product(range(L),repeat=3))
    labels = {}
    for p in sites:
        if faces and p[0] in (0,L-1):
            labels[p] = int(p[0]!=0)
        else:
            labels[p] = len(labels)+2
    if not faces:
        labels[sites[0]],labels[sites[-1]] = 0,1
    g = []
    for p in sites:
        for d in range(3):
            if p[d]+1==L:
                continue
            q = tuple(x+(i==d) for i,x in enumerate(p))
            u,v = labels[p],labels[q]
            if u==v:
                continue
            forced = not faces and ((d==0 and p[1:]==(0,0)) or
                     (d==1 and p[0]==L-1 and p[2]==0) or (d==2 and p[:2]==(L-1,L-1)))
            if not forced:
                if rng.random()<0.12:
                    continue
                if rng.random()<(0.17 if d==0 else 0.5):
                    u,v = v,u
            g.append((u,v,1))
    live = sorted({0,1}|{w for u,v,c in g for w in (u,v)})
    index = {w:i for i,w in enumerate(live)}
    return len(live),[(index[u],index[v],c) for u,v,c in g]


def simulate(n,g,seed):
    import numpy as np
    h,c = lift(g,0,1)
    P,K,T = parameters(len(g),sum(w for u,v,w in g))
    rows,safe = knots(h,P,K,Random(seed))
    assert safe
    size = len(h)
    x = np.array([w/2 for u,v,w in h])
    idx = np.array([bisect_left(row,(z,)) for row,z in zip(rows,x)])
    initial = idx.copy()
    D = np.zeros((n,size))
    for i,(u,v,_) in enumerate(h):
        D[u,i] = 1
        D[v,i] = -1
    # Only the initial dense constrained inverse is formed from scratch.
    inv = (2*x)**2
    G = D*inv
    M = np.diag(inv)-G.T@np.linalg.pinv(G@D.T,rcond=1e-14)@G
    M = (M+M.T)*0.5
    v = M@(-np.array(c,dtype=float))
    low = np.array([float(r[j-1][0]) if j else -np.inf for r,j in zip(rows,idx)])
    high = np.array([float(r[j][0]) if j<len(r) else np.inf for r,j in zip(rows,idx)])
    now,trial = 0.,1.
    for step in range(200*size):
        with np.errstate(divide='ignore',invalid='ignore'):
            gap = np.where(v==0,np.inf,(np.where(v>0,high,low)-x)/v)
        i = int(gap.argmin())
        stop = min(now+gap[i],T)
        assert now<stop
        while trial<=stop:
            ans = decode(n,g,0,1,x+(trial-now)*v)
            if ans is not None:
                return ans[0],step,step-int(np.abs(idx-initial).sum()),int(trial)
            assert trial<T
            trial = min(T,trial*2)
        x += (stop-now)*v
        now = stop
        up = v[i]>0
        r,w = rows[i][idx[i] if up else idx[i]-1]
        change = float(w if up else -w)
        idx[i] += 1 if up else -1
        x[i] = float(r)
        j = idx[i]
        low[i] = float(rows[i][j-1][0]) if j else -np.inf
        high[i] = float(rows[i][j][0]) if j<len(rows[i]) else np.inf
        column = M[:,i].copy()
        denom = 1+change*column[i]
        assert denom>0
        factor = change/denom
        v -= factor*v[i]*column
        M -= factor*np.outer(column,column)
    raise ArithmeticError('no certified solution')


if __name__=='__main__':
    print('L faces vertices arcs flow events recross time')
    for L in (3,4,5):
        for faces in (False,True):
            n,g = cube(L,123+L,faces)
            print(L,int(faces),n,len(g),*simulate(n,g,54+L),flush=True)
