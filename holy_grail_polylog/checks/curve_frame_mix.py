"""Verify the two-block construction, including ordinary-part null directions."""
from itertools import combinations
import numpy as np

from curve_product_frame import spaces


def prepare(W,E,M,H):
    O = np.setdiff1d(np.arange(len(W)),E)
    active = np.flatnonzero(np.any(W[E]!=0,axis=0))
    free = np.setdiff1d(np.arange(W.shape[1]),active)
    row,ker = spaces(W[E][:,active])
    A = np.hstack((W[:,free],W[:,active]@ker))
    B = W[:,active]@row
    assert np.linalg.norm(A[E])<1e-12
    A[E] = 0
    r = len(row.T)
    assert r>0
    beta = np.linalg.svd(B[E],compute_uv=False)[-1]
    U = spaces(A.T)[0]
    target = B-U@(U.T@B)
    l = int(np.ceil(H**4*np.log(4*M*H/beta)))
    V = B.copy()
    for _ in range(l):
        V -= A@(A.T@V)/H**2
    assert np.linalg.norm(V-target,2)<=beta/(4*M)+1e-12
    _,sing,v = np.linalg.svd(V[O],full_matrices=True)
    V = V@v.T
    ordinary = V[O].T@V[O]
    assert np.linalg.norm(ordinary-np.diag(np.diag(ordinary)))<1e-11
    return A,V,O,l,r-np.sum(sing>1e-9)


def run(name,W,E,rng):
    H,M,D = 1.6,1024,2
    rank = spaces(W.T)[0].shape[1]
    s = np.linalg.svd(W,compute_uv=False)[:rank]
    assert s[-1]>=1/H and s[0]<=H
    A,V,O,l,zero = prepare(W,E,M,H)
    r = V.shape[1]
    worst,best,bad = 0,np.inf,0
    for i in range(48):
        R = 2.**rng.uniform(-1,1,len(W))
        R[E] = np.roll(np.resize([M,1/M,1.],len(E)),i)
        if i==0:
            R[E] = 1/M
        ordinary = V[O].T@V[O]
        scaled = R[E,None]*V[E]
        T = ordinary+scaled.T@scaled
        Q = np.linalg.inv(np.linalg.cholesky(T).T)
        assert np.linalg.norm(Q.T@T@Q-np.eye(r))<2e-7
        mix = R[:,None]*V@Q
        envelope = abs(mix)
        envelope[O] = R[O,None]*abs(V[O])@abs(Q)
        assert np.all(abs(mix)<=envelope+1e-10)
        assert np.max(np.linalg.norm(envelope,axis=0))<=D*np.sqrt(r)+1+1e-6
        bad = max(bad,np.max(np.linalg.norm(abs(scaled)@abs(Q),axis=0)))
        new = np.hstack([R[:,None]*A,mix])
        sv = np.linalg.svd(new,compute_uv=False)
        assert np.sum(sv>1e-7)==rank
        assert sv[rank-1]**2>=1/(8*H**2*D**6)
        worst,best = max(worst,sv[0]),min(best,sv[rank-1])
        # The old orthogonal complement imposes exact linear constraints
        # after inverse row scaling.
        dual = spaces(W.T)[1]
        err = np.linalg.norm(dual.T@(new/R[:,None]))
        assert err<1e-7
        z = rng.normal(size=len(W))
        a = abs(z)+1
        signed = (z[O]*R[O]@V[O])@Q+z[E]@mix[E]
        cost = (a[O]*R[O]@abs(V[O]))@abs(Q)+a[E]@abs(mix[E])
        assert np.max(abs(signed-z@mix))<1e-9
        assert np.max(abs(cost-a@envelope))<1e-9
    print('%s updates=48 rank=%d k=%d r=%d ordinary_null=%d iters=%d singular=[%.5g,%.5g] premature_abs=%.5g'
          %(name,rank,len(E),r,zero,l,best,worst,bad))


def ring(n):
    # Dyadic Haar differences span the gradient space of this oriented ring.
    H = []
    for j in range(n.bit_length()-1):
        length = 2**j
        for i in range(0,n,2*length):
            v = np.zeros(n)
            v[i:i+length],v[i+length:i+2*length] = 1,-1
            H.append(v/np.sqrt(2*length))
    W = np.array(H).T
    d = np.count_nonzero(W,axis=1).max()
    assert d<n-1
    pairs = []
    for i,j in combinations(range(n),2):
        outside = np.delete(abs(W),[i,j],axis=0)
        if np.all(outside.max(axis=0)>=abs(W).max(axis=0)/(2*n)):
            pairs.append([i,j])
    assert len(pairs)>=n*(n-1-d)/2
    E = np.array(pairs[0])
    scale = np.ones(n)
    scale[E] = n**3
    v = np.zeros(n)
    v[E] = [1,-1]
    scaled = W/scale[:,None]
    gram = np.linalg.norm(v@(scaled/np.linalg.norm(scaled,axis=0)))**2/2
    ratio = np.max(abs(v@scaled)/((abs(v)+2/n)@abs(scaled)))
    assert gram<=16*d/n**4 and ratio<=2/n
    print('ring=%d d=%d missed=%d gram=%.5g ratio=%.5g'%(n,d,len(pairs),gram,ratio))
    A,V,O,_,_ = prepare(W,E,n**3,1.6)
    stack = V/scale[:,None]
    Q = np.linalg.inv(np.linalg.qr(stack)[1])
    new = stack@Q
    envelope = abs(new)
    envelope[O] = abs(V[O])@abs(Q)
    score = np.max(abs(v@new)/((abs(v)+2/n)@envelope))
    assert score>.5
    print('recombined_ratio=%.5g'%score)
    return W,E


if __name__=='__main__':
    rng = np.random.default_rng(380)
    for n in [8,16,32,64]:
        W,E = ring(n)
    run('ring_grad',W,E,rng)
    run('ring_cycle',np.ones((n,1))/np.sqrt(n),E,rng)
    D = np.zeros((6,10))
    for i,(a,b) in enumerate([(0,1),(1,2),(2,0),(2,3),(3,4),(4,5),(5,3),(0,4),(1,4),(2,5)]):
        D[a,i],D[b,i] = 1,-1
    grad,cycle = spaces(D)
    for name,base in [('grad',grad),('cycle',cycle)]:
        # Redundant columns; polynomial iteration is genuinely needed.
        h = base.shape[1]
        W = np.hstack([base*np.linspace(.7,1.4,h),.24*base])
        run(name,W,np.array([0,1,2,3,7,8]),rng)
