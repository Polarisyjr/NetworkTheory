"""Reproducible small dense checks of the spatial and temporal decompositions."""
from itertools import product
from random import Random
import numpy as np

from curve_far import Tree,Version


def grid(side,seed):
    rng = Random(seed)
    shape = (side,)*3 if isinstance(side,int) else side
    xyz = list(product(*map(range,shape)))
    ids = {x:i for i,x in enumerate(xyz)}
    edges,sites = [],[]
    for x in xyz:
        for j in range(3):
            z = tuple(v+int(i==j) for i,v in enumerate(x))
            if z not in ids:
                continue
            # Preserve a connected backbone. Remove a sample of the remaining edges.
            if j!=0 and (x[0]!=0 or j==2 and x[1]!=0) and rng.random()<.22:
                continue
            edges.append((ids[x],ids[z]))
            sites.append(x)
    D = np.zeros((len(xyz),len(edges)))
    for i,(u,v) in enumerate(edges):
        D[u,i],D[v,i] = 1,-1
    return D[1:],sites


def direct(D,h):
    W = D/h
    return np.diag(1/h)-W.T@np.linalg.solve(W@D.T,W)


def trial(side,count,seed):
    rng = Random(seed)
    D,sites = grid(side,seed)
    size = side if isinstance(side,int) else max(side)
    tr = Tree(sites,(size-1).bit_length())
    m = len(sites)
    h = np.array([2.**rng.randint(-2,2) for _ in sites])
    b = np.array([rng.uniform(-1,1) for _ in sites])
    A = direct(D,h)
    first = Version(tr,A,A@b)
    history = [(first,h.copy(),b.copy())]
    mx = err = 0
    lazy = []
    mincost = m
    for j in range(1,count+1):
        i = rng.randrange(m)
        b[i] += rng.uniform(-1,1)
        if j%3:
            h[i] = 2.**rng.randint(-3,3)
        # Clear the low bit, so that the dependency depth is at most log(count).
        start = j&(j-1)
        old,H,B = history[start]
        E = np.flatnonzero((h!=H)|(b!=B))
        assert len(E)
        new,z,mark,dim = old.edit(E,h[E]-H[E],b[E]-B[E])
        history.append((new,h.copy(),b.copy()))
        exact = direct(D,h)
        A,y = new.full()
        error = max(np.max(abs(A-exact)),np.max(abs(y-exact@b)),
                    np.max(abs(z-(exact@b-direct(D,H)@B))))
        assert error<1e-7 and np.linalg.norm(D@y)<1e-7
        err = max(err,error)
        mx = max(mx,len(E))
        mincost = min(mincost,dim)
        lazy.append(sum(np.linalg.norm(v)>1e-9 for v in new.tags.values()))
        if j%7==0:
            past,H,B = rng.choice(history)
            A,y = past.full()
            assert np.max(abs(A-direct(D,H)))<1e-7
            assert np.max(abs(y-A@B))<1e-7
    assert max(lazy)
    if not isinstance(side,int):
        assert mincost<m//2
    print('side m versions max_batch smallest_frontier most_live_tags error_lt_1e-7',
          side,m,count,mx,mincost,max(lazy),err<1e-7,flush=True)


def probe_tube():
    # Dense audit of simultaneous probing by colour. The measured rank is used
    # here to size probes, whereas the theorem takes an a priori rank bound.
    D,sites = grid((64,2,2),716)
    tr = Tree(sites,6)
    m = len(sites)
    rng = np.random.RandomState(1292)
    h = 2.**rng.randint(-2,3,m)
    exact = direct(D,h)
    cells,_ = tr.expose(set(tr.boxes))
    approx = np.zeros_like(exact)
    calls = pairs = 0
    maxrank = 0
    for d in range(1,7):
        todo = [(a,b) for a,b,k in cells if a[0]==d and k!='split']
        old = approx.copy()
        new = {}
        def colour(a):
            return tuple(i%7 for i in a[1:])
        for key in sorted({colour(b) for a,b in todo}):
            group = [(a,b) for a,b in todo if colour(b)==key]
            assert len({a for a,b in group})==len(group)
            rank = max(np.linalg.matrix_rank(exact[np.ix_(tr.rows[a],tr.rows[b])],tol=1e-10)
                       for a,b in group)
            maxrank = max(maxrank,rank)
            probe = np.zeros((m,rank+10))
            for b in set(v for u,v in group):
                q = tr.rows[b]
                probe[q] = rng.choice([-1.,1.],size=(len(q),rank+10))
            sample = (exact-old)@probe
            calls += rank+10
            for a,b in group:
                I,J = tr.rows[a],tr.rows[b]
                true = exact[np.ix_(I,J)]
                assert np.linalg.norm(sample[I]-true@probe[J])<1e-6
                U,s,_ = np.linalg.svd(sample[I],full_matrices=False)
                new[a,b] = U[:,s>1e-11]
        for key in sorted({colour(a) for a,b in todo}):
            group = [(a,b) for a,b in todo if colour(a)==key]
            probe = np.zeros((m,max(new[p].shape[1] for p in group)))
            # One target per source is needed in the transposed pass.
            for lane in range(max(sum(x==a for x,y in group) for a,b in group)):
                sub = []
                for a in sorted({a for a,b in group}):
                    choices = [(x,y) for x,y in group if x==a]
                    if lane<len(choices):
                        sub.append(choices[lane])
                probe.fill(0)
                for a,b in sub:
                    U = new[a,b]
                    probe[tr.rows[a],:U.shape[1]] = U
                ans = (exact-old).T@probe
                calls += probe.shape[1]
                for a,b in sub:
                    U = new[a,b]
                    approx[np.ix_(tr.rows[a],tr.rows[b])] = U@ans[tr.rows[b],:U.shape[1]].T
                    pairs += 1
    assert np.max(abs(exact-approx))<1e-7
    # Batched homotopy on a restricted set, with no inverse of the edit itself.
    E = rng.choice(m,32,replace=False)
    final = h.copy()
    final[E] = 2.**rng.randint(-11,12,len(E))
    x = exact[np.ix_(E,E)]
    S = h[E].copy()
    c,d = 1/h[E],1/final[E]
    steps = 0
    # Advance the common interpolation parameter, bounding both ratios.
    t = 0.
    while t<1:
        w = (1-t)*c+t*d
        t = min(1.,t+.25*min(w[abs(c-d)>0]/abs(c-d)[abs(c-d)>0]))
        nxt = 1/((1-t)*c+t*d)
        diff = nxt-S
        assert max(abs(diff/S))<.5
        term = x.copy()
        y = x.copy()
        for _ in range(44):
            term = -(x*diff)@term
            y += term
        x = (y+y.T)/2
        S = nxt
        steps += 1
    truth = direct(D,final)
    assert np.max(abs(x-truth[np.ix_(E,E)]))<1e-7
    print('probe m pairs max_local_rank probe_columns steps error_lt_1e-7',
          m,pairs,maxrank,calls,steps,True,flush=True)


if __name__=='__main__':
    probe_tube()
    trial((32,2,2),6,3301)
    trial(4,17,4552)
    trial(5,19,8341)
