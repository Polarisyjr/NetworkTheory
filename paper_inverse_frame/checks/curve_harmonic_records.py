"""Dense certificates on small graphs and sparse local pushes on wired cubes."""
from collections import deque
from itertools import product, permutations
from math import log, sin, pi, sqrt
from random import Random
import numpy as np


def cube(side, seed, weighted=False):
    rng = Random(seed)
    pts = list(product(range(1,side+1),repeat=3))
    rng.shuffle(pts)
    n = len(pts)
    ix = {p:i for i,p in enumerate(pts)}
    edges = []
    for i,p in enumerate(pts):
        for d in range(3):
            for a in [-1,1]:
                v = tuple(x+a*(j==d) for j,x in enumerate(p))
                j = ix.get(v,n)
                if j>i:
                    edges.append((i,j,2**rng.randrange(12) if weighted else 1))
    val = np.array([np.prod([sin(pi*x/(side+1)) for x in p]) for p in pts])
    return edges, val/np.linalg.norm(val), 12*sin(pi/(2*(side+1)))**2


def adjacency(edges,n):
    nbr = [[] for _ in range(n+1)]
    for u,v,c in edges:
        nbr[u].append((v,c))
        nbr[v].append((u,c))
    return nbr,[sum(c for v,c in row) for row in nbr]


def local(n,edges,denom,psi,lam,dense=False):
    nbr,degree = adjacency(edges,n)
    table = np.zeros((n+1,n)) if dense else None
    q = np.zeros(n)
    val,support,work,energy = 0.,0,0,0.
    for i in range(n):
        # All state variables are measured in multiples of 1/denom.
        residual,g = {},{i:denom}
        queue,waiting = deque(),set()
        def push(u,steps):
            for v,c in nbr[u]:
                if v>=i:
                    continue
                residual[v] = residual.get(v,0)+steps*c
                if residual[v]>=degree[v] and v not in waiting:
                    queue.append(v)
                    waiting.add(v)
        push(i,denom)
        work += len(nbr[i])
        while queue:
            u = queue.popleft()
            waiting.remove(u)
            steps,residual[u] = divmod(residual[u],degree[u])
            assert steps>0
            g[u] = g.get(u,0)+steps
            push(u,steps)
            work += len(nbr[u])
        q[i] = (denom*degree[i]-sum(c*g.get(v,0) for v,c in nbr[i]))/denom
        assert q[i]>0 and max(g.values())<=denom
        assert all(0<=z<degree[v] for v,z in residual.items())
        support += len(g)
        val += lam*sum(psi[u]*z/denom for u,z in g.items())**2/q[i]
        energy += 1-sum(g.get(u,0)*z for u,z in residual.items())/(denom**2*q[i])
        if dense:
            for u,z in g.items():
                table[u,i] = z/denom
    return table,q,val,support,work,energy/n


def exact(n,edges):
    grad = np.zeros((len(edges),n+1))
    for i,(u,v,c) in enumerate(edges):
        grad[i,u],grad[i,v] = sqrt(c),-sqrt(c)
    lap = grad.T@grad
    chol = np.linalg.cholesky(lap[:-1,:-1])
    d = np.diag(chol)**2
    h = np.zeros((n+1,n))
    h[:-1] = np.linalg.solve(chol.T,np.diag(np.sqrt(d)))
    return grad,lap,d,h


def verify(side,seed,weighted):
    n = side**3
    edges,psi,lam = cube(side,seed,weighted)
    grad,lap,d,h = exact(n,edges)
    A = grad@h/np.sqrt(d)
    np.testing.assert_allclose(A.T@A,np.eye(n),atol=2e-9)
    np.testing.assert_allclose(np.triu(lap@h,1),0,atol=1e-7)
    assert h.min()>-1e-9 and h.max()<1+1e-9
    H = h.sum(axis=1).max()
    assert H<=np.log2(100*(n+1)**2)
    g,q,val,supp,work,energy = local(n,edges,32,psi,lam,True)
    assert (g-h).max()<1e-8 and (d-q).max()<1e-8
    B = grad@g/np.sqrt(q)
    residual = np.triu(-lap@g,1)
    np.testing.assert_allclose(q-d,(h*residual).sum(axis=0),atol=1e-7)
    mass = np.diag(lap)@h
    err = ((A-B)**2).sum(axis=0)
    assert np.all(err<=mass/(32*d)+1e-7)
    assert err.sum()<=sqrt(2*mass.sum()*(1/d).sum()/32)+1e-7
    assert abs((B**2).sum()/n-energy)<1e-8
    for f,F in [(g,B),(h,A)]:
        w = np.array([f[u]+f[v] for u,v,_ in edges])+2/(n+1)
        assert (F**2/w).sum(axis=0).max()<log(n+2)+1e-7
        assert np.linalg.norm(abs(F),2)**2<=(2*H+2)*log(n+2)
    if not weighted:
        mode = grad[:,:n]@psi/sqrt(lam)
        assert abs(np.linalg.norm(mode)-1)<1e-10
        assert abs(np.linalg.norm(B.T@mode)**2-val)<1e-8
        green = np.linalg.inv(lap[:n,:n])
        assert (h[:n]-green*d).max()<1e-8
        bound = lam*max(psi**2)*supp*6*(green**2).sum(axis=0).max()
        assert val<=bound
    return H,np.linalg.norm(abs(A),2),err.mean(),np.linalg.norm(A-B,2)


def all_orders():
    edges = [(0,1,1),(1,2,4),(2,3,1),(3,4,2),(4,5,2),(0,4,1),(1,3,8)]
    moments = []
    for order in permutations(range(5)):
        ix = {v:i for i,v in enumerate(order+(5,))}
        h = exact(5,[(ix[u],ix[v],w) for u,v,w in edges])[-1]
        moments.append([2**h[ix[v]].sum() for v in range(5)])
    ans = np.mean(moments,axis=0).max()
    assert ans<=6
    print('orders=%d max_mean_exp2=%.5f bound=6' % (len(moments),ans))


if __name__=='__main__':
    all_orders()
    for w in [False,True]:
        for s in [3,4,5,6]:
            data = [verify(s,seed,w) for seed in [65,218,812]]
            print('weighted=%d L=%d max_records=%.3f abs_op=%.3f mean_sq=%.5f op_err=%.4f'
                  % (w,s,*np.max(data,axis=0)))
    for s in [4,8,12,16,24,32]:
        edges,psi,lam = cube(s,2026)
        for denom in [8,32]:
            _,_,val,nnz,steps,en = local(s**3,edges,denom,psi,lam)
            print('L=%d denom=%d entries=%d edge_visits=%d mean_col_energy=%.5f first_mode=%.5f'
                  % (s,denom,nnz,steps,en,val))
