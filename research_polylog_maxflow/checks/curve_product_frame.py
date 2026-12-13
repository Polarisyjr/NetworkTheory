"""Small product complexes, planar apex factors, constraints and paired descent."""
from functools import reduce
from itertools import combinations
from math import ceil, log2, sqrt
import numpy as np

from curve_resolvent_frame import piece


def axes(kind, n, rng):
    if kind == 'wired':
        D = np.eye(n,n+1,k=1)-np.eye(n,n+1)
    else:
        nodes = np.eye(n)
        if kind == 'star':
            D = nodes[:,[0]]-nodes[:,1:]
        elif kind == 'ring':
            D = nodes-np.roll(nodes,-1,axis=1)
        else:
            assert kind == 'path'
            D = nodes[:,:-1]-nodes[:,1:]
    s = 2.**rng.integers(-2,3,size=D.shape[1])
    return D,s


def scales(eig, factor=1):
    pos = eig[eig>1e-9]
    return [2.**j for j in range(ceil(-log2(factor*pos.max())),ceil(-log2(pos.min()))+1)]


def apex(kind,rng):
    D,s = axes(kind,6,rng)
    t = 4
    T = np.eye(len(s))
    if kind == 'star':
        T -= np.eye(len(s),k=-1)
    # Face potentials -> original physical currents T and spoke currents DT.
    R = np.vstack([s[:,None]*T,sqrt(t)*D@T])
    M = R.T@R
    assert np.max(M-np.diag(np.diag(M)))<=0 and M.sum(axis=1).min()>=0
    out = []
    reps = 16
    for r in scales(np.linalg.eigvalsh(M)):
        A = np.eye(len(s))+r*M
        P = np.linalg.inv(A)
        for _ in range(reps):
            old = np.zeros_like(A)
            active = np.arange(len(s))
            for j in range(18):
                if not len(active):
                    break
                a = .5**j
                for i in active:
                    y = piece(A,i,P[:,i]>.75*a,P[:,i],a)
                    if np.any(y!=old[:,i]):
                        out.append(sqrt(r/(a*reps))*(y-old[:,i]))
                    old[:,i] = y
                active = active[rng.random(len(active))<.5]
    U = R@np.array(out).T
    X = U[:len(s)]
    F = D/s
    assert np.linalg.norm(U[len(s):]-sqrt(t)*F@X)<1e-10
    q = np.linalg.cholesky(np.eye(len(s))+t*F.T@F)
    vals = np.linalg.eigvalsh(q.T@(X@X.T)@q)
    assert vals[0]>.01 and vals[-1]<100
    print('apex=%s columns=%d spectrum=[%.5g,%.5g]'%(kind,len(out),vals[0],vals[-1]))


def spaces(A):
    _,s,v = np.linalg.svd(A,full_matrices=True)
    rank = np.sum(s>1e-9)
    return v[:rank].T,v[rank:].T


def restrict(W,L):
    # Keep pending coefficient vectors in their images under W.
    blocks = np.split(W,W.shape[1],axis=1)
    released = []
    while len(blocks)>1:
        pairs = []
        for i in range(0,len(blocks),2):
            V = np.hstack(blocks[i:i+2])
            top,kernel = spaces(L@V)
            pairs.append(V@top)
            released.append(V@kernel)
        blocks = pairs
    result = np.hstack(released)
    assert np.linalg.norm(L@result)<1e-7
    return result


def verify(A,W,low,high):
    _,kernel = spaces(A)
    assert np.linalg.norm(A@W)<1e-7
    vals = np.linalg.eigvalsh(kernel.T@(W@W.T)@kernel)
    assert vals.min()>low-1e-7 and vals.max()<high+1e-7
    return len(vals),vals.min(),vals.max()


def paired(F,W,s,rng):
    grad,_ = spaces(F)
    m = len(s)
    ratios,mu = [],[]
    for _ in range(12):
        u = s*rng.uniform(.75,1.75,m)
        v = u*2.**rng.integers(0,15,size=m)
        flip = rng.random(m)<.5
        a,b = np.where(flip,v,u),np.where(flip,u,v)
        r = b*b/(a*a+b*b)
        sigma = 1/np.hypot(1/a,1/b)
        assert np.all((.5*s<=sigma)&(sigma<=2*s))
        c,h = W/s[:,None],s[:,None]*grad
        V = np.block([[(a*r)[:,None]*c,h/a[:,None],np.diag(a)],
                      [(-b*(1-r))[:,None]*c,-h/b[:,None],np.diag(b)]])
        V = V[:,np.linalg.norm(V,axis=0)>1e-9]
        unit = V/np.linalg.norm(V,axis=0)
        lower = min(1,np.linalg.eigvalsh(unit@unit.T).min())
        assert lower>1e-9
        x = rng.uniform(-1.,1.,2*m)
        x[0] = 1.
        p = 12
        cost = abs(x)**(p-2)
        z = x*cost
        f = np.mean(abs(x)**p)
        score = abs(z@V)
        B = cost@abs(V)
        length = abs(V).sum(axis=0)
        i = np.argmax(score/(B+2**ceil(log2(f))*length))
        ratios_now = score/(B+f*length)
        d = np.count_nonzero(V,axis=1).max()
        assert ratios_now[i]>=max(ratios_now.max()/2,sqrt(lower/(112*d)))-1e-10
        ratios.append(ratios_now[i])
        mu.append(lower)
    print('paired=12 min_mu=%.5g min_ratio=%.5g'%(min(mu),min(ratios)))


def product(spec,rng):
    axis = [axes(kind,n,rng) for kind,n in spec]
    factors = [D/s for D,s in axis]
    Id = [np.eye(len(F)) for F in factors]
    dims = range(len(axis))

    def tensor(change):
        return reduce(np.kron,[change.get(i,Id[i]) for i in dims])

    F = np.hstack([tensor({i:A}) for i,A in enumerate(factors)])
    s = np.concatenate([tensor({i:np.diag(sc)}).diagonal() for i,(_,sc) in enumerate(axis)])
    sizes = [tensor({i:A}).shape[1] for i,A in enumerate(factors)]
    blocks = []

    def add(parts):
        k = next(iter(parts.values())).shape[1]
        if k:
            blocks.append(np.vstack([parts[i] if i in parts else np.zeros((sizes[i],k)) for i in dims]))

    for i,A in enumerate(factors):
        kernel = spaces(A)[1]
        if kernel.shape[1]:
            add({i:tensor({i:kernel})})
    times = scales(np.concatenate([np.linalg.eigvalsh(A.T@A) for A in factors]),2)
    for t in times:
        X,Y = [],[]
        for A in factors:
            root = np.linalg.cholesky(np.eye(A.shape[1])+t*A.T@A)
            X.append(np.linalg.inv(root.T))
            Y.append(sqrt(t)*A@X[-1])
        for i,j in combinations(dims,2):
            add({i:tensor({i:X[i],j:Y[j]}),j:-tensor({i:Y[i],j:X[j]})})
    W = np.hstack(blocks)
    upper = 1+len(times)*len(spec)*(len(spec)-1)//2
    print('product='+','.join(k+str(n) for k,n in spec),
          'm=%d columns=%d'%W.shape,'rank=%d spectrum=[%.5g,%.5g]'%verify(F,W,1/9,upper))
    if spec[0][0]=='wired':
        s = np.r_[s,16.]
        row = np.zeros(len(s))
        row[:sizes[0]//len(axis[0][1])] = 1
        row[-1] = -1
        row /= s
        F = np.vstack([np.pad(F,((0,0),(0,1))),row])
        W = np.pad(W,((0,1),(0,1)))
        W[-1,-1] = 1
        W = restrict(W,row[None,:])
        print('two_faces rank=%d spectrum=[%.5g,%.5g]'%verify(F,W,1/9,upper))
        paired(F,W,s,rng)
    L = np.eye(len(s))[[1,3,6]]
    reduced = restrict(W,L)
    print('delete=3 rank=%d spectrum=[%.5g,%.5g]'%verify(np.vstack([F,L]),reduced,1/9,upper))


if __name__=='__main__':
    rng = np.random.default_rng(1782)
    for kind in ['path','ring','star','wired']:
        apex(kind,rng)
    product([('path',3)]*3,rng)
    product([('star',5),('ring',3),('path',2)],rng)
    product([('ring',3),('path',2),('star',3),('path',2)],rng)
    product([('wired',3),('path',3),('path',3)],rng)
    product([('wired',2),('star',4),('ring',3)],rng)
