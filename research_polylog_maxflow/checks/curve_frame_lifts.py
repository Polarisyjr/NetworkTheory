"""Local bypass and cut updates on a 3D box, using dense baseline bases."""
from itertools import product
import numpy as np

from curve_product_frame import spaces


def grid(n):
    nodes = list(product(range(n),repeat=3))
    ids = {v:i for i,v in enumerate(nodes)}
    edges = []
    for p in nodes:
        for j in range(3):
            q = tuple(x+int(i==j) for i,x in enumerate(p))
            if q in ids:
                edges.append((p,q))
    m = len(edges)
    D = np.zeros((len(nodes),m))
    edge = {e:i for i,e in enumerate(edges)}
    C,G = {},{}
    for i,(p,q) in enumerate(edges):
        D[ids[p],i] = 1
        D[ids[q],i] = -1
    for i,(p,q) in enumerate(edges):
        x,y,z = p
        if y%2 or y+1==n:
            continue
        if q[0]>x:
            a,b = (x,y+1,z),(x+1,y+1,z)
            c = np.zeros(m)
            c[[i,edge[p,a],edge[a,b],edge[q,b]]] = [1,-1,-1,1]
            C[i] = c
        if q[1]>y:
            G[i] = D[ids[p]].copy()
    return D,C,G


def check(W,updated,bank,active,R):
    keys = sorted(active)
    lift = np.column_stack([bank[i] for i in keys])
    assert np.array_equal(lift[keys,:],np.eye(len(keys)))
    assert np.linalg.norm(updated-(W-lift@W[keys,:]))<1e-10
    table = R[:,None]*np.hstack([updated,lift/R[keys]])
    sv = np.linalg.svd(table,compute_uv=False)
    K = 6*(1+np.linalg.norm(lift,2))
    assert sv[0]<=K and sv[W.shape[1]-1]>=1/K
    assert np.sum(sv>1e-8)==W.shape[1]
    return table,sv[W.shape[1]-1],sv[0]


def trial(n,rng):
    D,C,G = grid(n)
    Y,W = spaces(D)
    m = D.shape[1]
    assert len(C)+len(G)<=m
    assert np.linalg.norm(D@np.column_stack(list(C.values())))==0
    assert np.linalg.norm(W.T@np.column_stack(list(G.values())))<1e-9
    assert np.any(np.column_stack(list(C.values()))[list(G)])
    assert np.any(np.column_stack(list(G.values()))[list(C)])
    A,B = set(),set()
    U,V = W.copy(),Y.copy()
    edits,lo,hi,mu = [],np.inf,0,np.inf
    for step in range(49):
        for types,active,base,now in [(C,A,W,U),(G,B,Y,V)]:
            for i in (types if step==0 else [int(rng.choice(list(types)))]):
                ids = np.flatnonzero(types[i])
                now[ids] += (1 if i in active else -1)*np.outer(types[i][ids],base[i])
                active.symmetric_difference_update({i})
                edits.append(len(ids))
        R = 2.**rng.uniform(-1,1,m)
        R[sorted(A)] = 2.**rng.integers(1,24,len(A))
        R[sorted(B)] = 2.**(-rng.integers(1,24,len(B)))
        X,x,y = check(W,U,C,A,R)
        Z,z,t = check(Y,V,G,B,1/R)
        assert np.linalg.norm(X.T@Z)<1e-6
        lo,hi = min(lo,x,z),max(hi,y,t)
        T = np.hstack([X,Z])
        lengths = np.linalg.norm(T,axis=0)
        good = lengths>1e-9
        T = T[:,good]/lengths[good]
        lower = np.linalg.eigvalsh(T@T.T).min()
        assert lower>1e-6
        mu = min(mu,lower)
    print('side=%d m=%d initial_A=%d initial_B=%d states=49 edits=%d max_rows=%d sv=[%.5g,%.5g] min_mu=%.5g'
          %(n,m,len(C),len(G),len(edits),max(edits),lo,hi,mu))


if __name__=='__main__':
    rng = np.random.default_rng(129)
    trial(3,rng)
    trial(4,rng)
