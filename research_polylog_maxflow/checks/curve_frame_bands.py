"""Kruskal corrections, full-face bundles and interval selection."""
from itertools import product
import numpy as np


def incidence(n,edges):
    D = np.zeros((n,len(edges)),dtype=np.int64)
    for j,(a,b) in enumerate(edges):
        D[a,j] += 1
        D[b,j] -= 1
    return D


def contract(n,edges,bands):
    label = np.arange(n)
    forest,small = [],[]
    for k in sorted(set(bands)):
        ids = np.flatnonzero(bands==k)
        old = label.copy()
        quotient = [(old[edges[j][0]],old[edges[j][1]]) for j in ids]
        mat = np.zeros((n,len(edges)),dtype=np.int64)
        mat[:,ids] = incidence(n,quotient)
        small.append(mat[np.any(mat!=0,axis=1)])
        for j in ids:
            x,y = edges[j]
            if label[x]!=label[y]:
                forest.append(j)
                label[label==label[x]] = label[y]
    return forest,np.vstack(small)


def paths(D,forest):
    P = np.zeros((D.shape[1],)*2,dtype=np.int64)
    P[forest] = np.rint(np.linalg.lstsq(D[:,forest],D,rcond=None)[0]).astype(int)
    assert np.array_equal(D@P,D)
    return P


def apply(n,edges,forest,u,v):
    # Independent tree pass for both actions, with signed integer inputs.
    graph = [[] for _ in range(n)]
    for i in forest:
        a,b = edges[i]
        graph[a].append((b,i,1))
        graph[b].append((a,i,-1))
    potential = np.zeros(n,dtype=np.int64)
    parent,order = {},[]
    for root in range(n):
        if root in parent:
            continue
        parent[root] = None
        stack = [root]
        while stack:
            a = stack.pop()
            for b,i,sign in graph[a]:
                if b not in parent:
                    parent[b] = (a,i,sign)
                    potential[b] = potential[a]-sign*v[i]
                    stack.append(b)
                    order.append(b)
    demand = np.zeros(n,dtype=np.int64)
    dual = np.zeros(len(edges),dtype=np.int64)
    for i,(a,b) in enumerate(edges):
        demand[a] += u[i]
        demand[b] -= u[i]
        dual[i] = potential[a]-potential[b]
    flow = np.zeros_like(dual)
    for b in reversed(order):
        a,i,sign = parent[b]
        flow[i] = -sign*demand[b]
        demand[a] += demand[b]
    return flow,dual


def check(n,edges,bands,rng):
    m = len(edges)
    D = incidence(n,edges)
    forest,small = contract(n,edges,bands)
    P = paths(D,forest)
    S = paths(small,forest)
    M = P-S
    assert not np.any(M@M)
    rows,cols = np.nonzero(M)
    assert np.all(bands[rows]<bands[cols])
    I = np.eye(m,dtype=np.int64)
    assert np.array_equal((I-M)@(I-S),I-P)
    u = (I-S)@rng.integers(-8,9,size=m)
    v = small.T@rng.integers(-8,9,size=len(small))
    du,dv = apply(n,edges,forest,u,v)
    # Reconstruct quotient edge endpoints from signed nonzeros.
    packed = [(int(c.argmax()),int(c.argmin())) if c.any() else (0,0) for c in small.T]
    a,b = apply(len(small),packed,forest,u,v)
    du,dv = du-a,dv-b
    assert np.array_equal(du,M@u) and np.array_equal(dv,M.T@v)
    assert not np.any(D@(u-du)) and not np.any((I-P).T@(v+dv))
    tau = 32.**bands
    bound = np.sum(abs(u)*tau+abs(v)/tau)/32
    assert max(tau*abs(du)+abs(dv)/tau)<=bound+1e-10
    return M


def grid(side):
    nodes = list(product(range(side),repeat=3))
    ids = {p:i for i,p in enumerate(nodes)}
    edges,bands = [],[]
    for p in nodes:
        for j in range(3):
            q = tuple(x+int(i==j) for i,x in enumerate(p))
            if q in ids:
                edges.append((ids[p],ids[q]))
                bands.append(int(p[0]<side//2<=q[0]))
    return len(nodes),edges,np.array(bands)


def neck(side,rng):
    # Two layers. In the lower layer a single edge joins the halves.
    nodes = list(product(range(2),range(side),range(side)))
    ids = {p:i for i,p in enumerate(nodes)}
    edges,bands,u = [],[],[]
    for p in nodes:
        for j in range(3):
            q = tuple(x+int(i==j) for i,x in enumerate(p))
            if q not in ids:
                continue
            if p[0]==0 and p[1]<side//2<=q[1]:
                if p[2]!=0:
                    continue
                bridge = len(edges)
            edges.append((ids[p],ids[q]))
            bands.append(int(j==0))
            u.append((1 if p[1]<side//2 else -1) if j==0 else 0)
    bands,u = np.array(bands),np.array(u)
    M = check(len(nodes),edges,bands,rng)
    D = incidence(len(nodes),edges)
    left = np.array([a==0 and b<side//2 for a,b,c in nodes])
    cut = left.astype(int)@D
    assert np.count_nonzero(cut[bands==0])==1 and abs(cut[bridge])==1
    assert abs(cut@u)==abs((M@u)[bridge])==side**2//2
    assert not np.any(D@(u-M@u))
    print('neck_side=%d m=%d forced_bridge=%d'%(side,len(edges),abs(cut@u)))


def intervals(rng):
    separated = 0
    for _ in range(500):
        n = int(rng.integers(2,30))
        sigma = 2.**rng.uniform(-15,15,n)
        y = rng.normal(size=n)
        t = rng.uniform(.1,3,n)
        g,c = sigma*y,sigma*t
        best = (abs(g[:,None]-g)/(c[:,None]+c)).max()
        cut = abs(sum(y/sigma))/sum(t/sigma)
        assert np.linalg.norm(y)<=np.sqrt(2)*max(cut,best)*np.linalg.norm(t)+1e-9
        threshold = best*rng.uniform(.5,1.5)
        left,right = g-threshold*c,g+threshold*c
        i,j = np.argmax(left),np.argmin(right)
        assert (best>threshold)==(left[i]>right[j])
        if left[i]>right[j]:
            separated += 1
            assert abs(g[i]-g[j])>threshold*(c[i]+c[j])
    print('bundles=500 separated=%d'%separated)


if __name__=='__main__':
    rng = np.random.default_rng(213)
    for _ in range(100):
        edges = [(j,j+1) for j in range(15)]+[tuple(e) for e in rng.integers(16,size=(32,2))]
        check(16,edges,rng.integers(5,size=len(edges)),rng)
    print('random=100 levels<=5 n=16 m=47 exact_integer_checks=passed')
    for side in [3,4,5]:
        n,edges,bands = grid(side)
        M = check(n,edges,bands,rng)
        print('side=%d m=%d across=%d transfers=%d max_row=%d'
              %(side,len(edges),bands.sum(),np.count_nonzero(M),abs(M).sum(axis=1).max()))
    intervals(rng)
    for side in [4,6,8]:
        neck(side,rng)
