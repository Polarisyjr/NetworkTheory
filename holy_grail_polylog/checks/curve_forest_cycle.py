"""Full rectangular port grids: routing masks, Haar cancellation, weighted lift."""
import numpy as np
from curve_read_grid import build


def haar(n):
    cols = [np.ones(n,dtype=np.int64)]
    def split(l,r):
        if r-l>1:
            mid = (l+r)//2
            v = np.zeros(n,dtype=np.int64)
            v[l:mid] = r-mid
            v[mid:r] = l-mid
            cols.append(v)
            split(l,mid)
            split(mid,r)
    split(0,n)
    U = np.stack(cols,axis=1)
    sq = (U*U).sum(axis=0)
    assert np.array_equal(U.T@U,np.diag(sq))
    return U


def check(a,rng):
    n = a*a
    H = 2**20*n*n.bit_length()**2
    X,B,D,meas,outs = build(a,rng,complete=True)
    # Wire order is input column, side, output row.
    L = np.where(np.repeat(X.T,2,axis=0).ravel()==1,H,2*H-2)
    shape = (a,2,n)
    powers = np.kron(haar(a),np.kron(haar(2),haar(n)))
    normsq = (powers*powers).sum(axis=0)
    U = powers/np.sqrt(normsq)
    assert np.linalg.norm(U.T@U-np.eye(len(L)))<1e-11
    keep = np.ones(shape,dtype=bool)
    keep[:,0,0] = False
    keep[0,0,:] = False
    keep = keep.ravel()
    assert np.linalg.norm(D@U[:,keep])<1e-10
    assert np.linalg.matrix_rank(D)==sum(~keep)
    Bint = B.astype(np.int64)
    widest = 0
    for packed in set(map(bytes,B.astype(np.int8))):
        row = np.frombuffer(packed,dtype=np.int8).astype(np.int64)
        if np.any(row):
            pts = np.argwhere(row.reshape(shape)!=0)
            lengths = pts.max(axis=0)-pts.min(axis=0)+1
            assert np.prod(lengths)==len(pts)
            assert abs(row.sum())==len(pts)
            widest = max(widest,np.count_nonzero((row@powers)[keep]))
    # Independently recover the coded bit through each actual output channel.
    W = np.linalg.svd(D,full_matrices=True)[2][sum(~keep):].T
    Z = B@W
    current = -Z@np.linalg.solve(W.T@(L[:,None]*W)+Z.T@Z,Z[meas].T)
    Y = 2*H*current[outs]
    ideal = np.where(X==1,1,H/(2*H-2))
    assert np.array_equal(Y>.75,X)
    assert np.max(np.sum(abs(Y-ideal),axis=0))<n/1023
    print("a=%d trees=%d rows=%d wires=%d widest=%d recovered=%d/%d" %
          (a,a+n,len(B),len(L),widest,np.count_nonzero((Y>.75)==X),X.size))

    # Physical voltages contain an exact large gradient plus local changes.
    bt = rng.integers(-100,101,len(B),dtype=np.int64)*1024
    bn = D.astype(np.int64).T@rng.integers(-100000,100001,len(D))-Bint.T@bt
    coef = (bn+Bint.T@bt)@powers[:,keep]
    assert not np.any(coef)
    rt,rn = np.ones(len(B)),L.astype(float)
    maxgap,maxbudget,minbudget,maxratio = 0.,0.,10.,0.
    for trial in range(24):
        if trial%4==0:
            i = rng.integers(len(L))
            bn[i] += 3
            coef += 3*powers[i,keep]
        elif trial%4==1:
            i = rng.integers(len(B))
            bt[i] -= 2
            coef -= 2*(Bint[i]@powers[:,keep])
        elif trial%4==2:
            i = rng.integers(len(L))
            rn[i] = L[i]*rng.uniform(1.,2.)
        else:
            i = rng.integers(len(B))
            rt[i] = rng.uniform(1.,2.)
        z = bn+Bint.T@bt
        assert np.array_equal(coef,z@powers[:,keep])
        c = coef/np.sqrt(normsq[keep])
        zstar = U[:,keep]@c
        # Check the lift and restricted inverse against a physical cycle basis.
        VtV = (B.T@(rt[:,None]*B))/np.sqrt(rn[:,None]*rn[None,:])
        M = np.eye(len(L))+VtV
        C = D/np.sqrt((abs(D)@(1/rn))[:,None]*rn[None,:])
        assert np.linalg.eigvalsh(C@C.T)[1]>.249999
        inv = np.linalg.inv(M)
        S = C@inv@C.T
        t = (inv-inv@C.T@np.linalg.pinv(S,hermitian=True)@C@inv)@(zstar/np.sqrt(rn))
        ref = W@np.linalg.solve(W.T@(rn[:,None]*W)+Z.T@(rt[:,None]*Z),W.T@z)
        true = np.sqrt(rn)*ref
        gap = np.linalg.norm(true-t)/(1e-25+np.linalg.norm(true))
        assert gap < 2e-5
        maxgap = max(maxgap,gap)
        E = t@M@t
        budget = c@c/H
        assert E*(1-1e-9)<=budget<=4.001*E
        maxbudget = max(maxbudget,budget/E)
        minbudget = min(minbudget,budget/E)
        maxratio = max(maxratio,np.sqrt((np.sum(bt**2/rt)+np.sum(bn**2/rn))/E))
    print("  edits=24 max_rel=%.3g budget/energy=[%.4f,%.4f] max_input/output=%.3g" %
          (maxgap,minbudget,maxbudget,maxratio))


def blocks(edges,r,l,rng,label):
    n = 1+max(max(pair) for pair in edges)
    b = len(edges)
    D = np.zeros((n,b))
    A = np.zeros((n*r,b*r*r*l))
    for j,(u,v) in enumerate(edges):
        D[u,j],D[v,j] = 1,-1
        for i in range(r):
            for h in range(r):
                start = ((j*r+i)*r+h)*l
                A[u*r+i,start:start+l] = 1
                A[v*r+h,start:start+l] = -1
    U = np.kron(np.kron(haar(r),haar(r)),haar(l))
    U = U/np.linalg.norm(U,axis=0)
    assert np.allclose(U.T@U,np.eye(len(U)))
    gamma = np.linalg.eigvalsh((D/np.sqrt(abs(D).sum(axis=1)[:,None]))@
                               (D/np.sqrt(abs(D).sum(axis=1)[:,None])).T)[1]
    hits,skip,peak,factor = 0,0,0,0
    # Remove the constant-potential freedom before the dense reference solve.
    grounded = A[:-1]
    pinv = np.linalg.solve(grounded@grounded.T,grounded)
    assert np.linalg.norm(grounded.T@(pinv@A.T)-A.T)<1e-9
    for trial in range(8):
        sparse = rng.integers(-3,4,A.shape[1])
        sparse[rng.random(len(sparse))<.993] = 0
        p = np.zeros(n*r)
        p[:r] = 55*rng.normal(size=r)
        z = A.T@p+sparse
        c = (z.reshape(b,-1)@U).reshape(b,r,r,l)
        c[abs(c)<1e-11] = 0
        # Full-volume branch of sparse potential iteration for this base.
        x = c[:,0,0,0].copy()
        p0 = np.zeros(n)
        for step in range(500):
            p0 += .5*(D@(x-D.T@p0))/abs(D).sum(axis=1)
        c[:,0,0,0] = x-D.T@p0
        for i in range(n):
            ids = np.flatnonzero(D[i])
            for h in range(1,r):
                keys = [(j,h,0,0) if D[i,j]>0 else (j,0,h,0) for j in ids]
                part = np.array([c[key] for key in keys])*D[i,ids]
                if 2*np.count_nonzero(part)>len(ids):
                    hits += 1
                    for j,key in zip(ids,keys):
                        c[key] -= D[i,j]*part.mean()
                else:
                    skip += 1
        new = (c.reshape(b,-1)@U.T).ravel()
        diff = z-new
        defect = np.linalg.norm(diff-grounded.T@(pinv@diff))
        peak = max(peak,defect)
        assert defect<1e-8,defect
        best = z-grounded.T@(pinv@z)
        assert np.linalg.norm(new)<=np.sqrt(2)*np.linalg.norm(best)+1e-8
        factor = max(factor,np.linalg.norm(new)/(1e-8+np.linalg.norm(best)))
    assert hits*skip>0
    print("base=%s copies=%d parallels=%d gap=%.4f centered=%d skipped=%d defect=%.2g max_ratio=%.5f" %
          (label,r,l,gamma,hits,skip,peak,factor))


if __name__=='__main__':
    rng = np.random.default_rng(879)
    for a in (2,4):
        check(a,rng)
    blocks([(0,i) for i in range(1,22)],5,3,rng,"star")
    blocks([(i,i^(1<<j)) for i in range(16) for j in range(4) if not (i>>j)&1],
           4,2,rng,"cube")
