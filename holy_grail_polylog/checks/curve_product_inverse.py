"""Separate scalar interpolation, sparse orthogonal analysis and edit tests."""
from decimal import Decimal as Dec, getcontext
from functools import reduce
from itertools import product
from math import prod
import numpy as np


def rational():
    getcontext().prec = 190
    delta = Dec(2)**-55
    vals = [delta, 1+delta, 3+delta]
    # Include the isolated tiny eigenvalue exactly as a node in this test.
    def weights(count):
        nodes = [delta]+[Dec(1)/2+Dec(7)*i/(2*count)
                         for i in range(1, count+1)]
        residue = [-2*t*prod((t+u)/(t-u) for u in nodes if t != u)
                   for t in nodes]
        rows = []
        for x in vals:
            row = [sum(a*b/((s+t)*(x+t)) for b,t in zip(residue,nodes))
                   for a,s in zip(residue,nodes)]
            rows.append(row)
        return rows,nodes
    first,s = weights(36)
    second,t = weights(54)
    err,amp = Dec(0), Dec(0)
    for i,j,k in product(range(3), repeat=3):
        y = sum(a*b/(u+v+vals[k]) for a,u in zip(first[i],s)
                for b,v in zip(second[j],t))
        if i+j+k == 0:
            y -= 1/(3*delta)
            ref = 0
        else:
            ref = 1/(vals[i]+vals[j]+vals[k]-3*delta)
        err = max(err, abs(y-ref))
        amp = max(amp, max(abs(a) for a in first[i]+second[j]))
    assert err < Dec('1e-11'), err
    print("rational shifts=%dx%d max_cardinal=%.3e spectral_error=%.3e" %
          (len(s),len(t),amp,err))


def path(n, rng):
    return (np.eye(n)[:-1]-np.eye(n)[1:])*rng.uniform(.4,2,(n-1,1))


def axis(n, rng):
    D = path(n,rng)
    L = D.T@D
    groups = {}
    def local(M, lo, hi, addr):
        if lo == hi:
            return []
        mid = (lo+hi)//2
        ids = list(range(lo,hi))
        ids.remove(mid)
        v = np.zeros(n)
        v[mid] = 1
        if ids:
            v[ids] = -np.linalg.solve(M[np.ix_(ids,ids)],M[ids,mid])
        v /= np.sqrt(v@M@v)
        groups.setdefault(addr,[]).append(v)
        return ([v]+local(M,lo,mid,addr+'0')+
                local(M,mid+1,hi,addr+'1'))
    for s in [.09, 1., 11.]:
        M = L+s*np.eye(n)
        A = np.stack(local(M,0,n,''),axis=1)
        assert np.linalg.norm(M@A@A.T-np.eye(n)) < 1e-11
    groups[''].append(np.ones(n)/np.sqrt(n))
    # Mark points by home. For every edge use the deeper home.
    home = ['']*n
    def label(lo, hi, addr):
        if lo < hi:
            mid = (lo+hi)//2
            home[mid] = addr
            label(lo,mid,addr+'0')
            label(mid+1,hi,addr+'1')
    label(0,n,'')
    def common(edge):
        loc = [max(home[i:i+2],key=len) for i in range(n-1)] if edge else home
        ids = [(a,D@v if edge else v) for a,vs in groups.items() for v in vs]
        m = len(loc)
        emitted = []
        def merge(addr, older):
            if addr not in groups:
                return np.empty((m,0))
            active = older+[v for a,v in ids if a == addr]
            direct = np.eye(m)[:,[a==addr for a in loc]]
            W = np.column_stack((direct,merge(addr+'0',active),merge(addr+'1',active)))
            if not W.shape[1]:
                return W
            A = W.T@np.column_stack(active)
            Q = np.linalg.qr(A,mode='complete')[0]
            keep = min(A.shape)
            for v in (W@Q[:,keep:]).T:
                emitted.append((addr,v))
            return W@Q[:,:keep]
        root = merge('',[])
        emitted.extend(('',v) for v in root.T)
        basis = np.stack([v for _,v in emitted],axis=1)
        assert np.linalg.norm(basis.T@basis-np.eye(m)) < 1e-11
        drop = max([abs(v@w) for a,v in ids for u,w in emitted
                    if not a.startswith(u)]+[0.])
        assert drop < 1e-11
        widths = [sum(a.startswith(u) for u,_ in emitted) for a,v in ids]
        return max(widths),np.count_nonzero(abs(basis)>1e-13,axis=1).max(),drop
    for edge in (False,True):
        width,row,drop = common(edge)
        print("axis n=%d edge=%d max_analysis=%d max_row=%d discarded=%.2e" %
              (n,edge,width,row,drop))


def grid(n, rng):
    axes = [path(n,rng) for _ in range(3)]
    blocks = [reduce(np.kron,[a if j == i else np.eye(n)
                              for j,a in enumerate(axes)]) for i in range(3)]
    return np.vstack(blocks)


def terminal(D, T):
    O = sorted(set(range(D.shape[1]))-set(T))
    L = D.T@D
    return L[np.ix_(T,T)]-L[np.ix_(T,O)]@np.linalg.solve(
        L[np.ix_(O,O)],L[np.ix_(O,T)])


def report(g, D, G, z, a, rng, zero=False):
    # Isolate the prefix rule with a tensor of independent orthonormal bases.
    n = int(round(len(z)**(1/3)))
    W = np.zeros((len(a),len(a)))
    size = len(a)//3
    for i in range(3):
        B = [np.linalg.qr(rng.normal(size=(r,r)))[0]
             for r in [n-int(j==i) for j in range(3)]]
        sl = slice(size*i,size*(i+1))
        W[sl,sl] = reduce(np.kron,B)
    Z = W.T@D@G
    c = Z@z+W.T@a
    eta = 1e-6 if zero else np.max(abs(g))*.65
    assert np.linalg.norm(W@c-g)<eta/8
    cand = set()
    count = 0
    s = (W!=0).sum(axis=1).max()
    for j in np.flatnonzero(c):
        for i in np.argsort(-abs(W[:,j])):
            if abs(W[i,j]*c[j])<.75*eta/s:
                break
            cand.add(i)
            count += 1
    assert count <= (4*s/(3*eta))**2*np.dot(c,c)*(1+1e-11)
    out = {i for i in cand if abs(W[i]@c)>=.75*eta}
    assert set(np.flatnonzero(abs(g)>=eta)) <= out
    assert all(abs(g[i])>=eta/2 for i in out)
    return len(out)


def failures(rng):
    n = 3
    D = grid(n,rng)
    D[0] *= 30
    # The strong edge and all its copies in the same slice share one scale.
    D[1:n*n] *= 30
    N = D.shape[1]
    G = np.linalg.pinv(D.T@D,hermitian=True)
    for mode in ('weak','split','rejoin','zero'):
        E = list(np.flatnonzero(D[:,0]))
        if mode in ('rejoin','zero'):
            E.extend(np.flatnonzero(D[:,-1]))
        new = D.copy()
        new[E] = 0
        if mode=='weak':
            new[E[-1]] = .025*D[E[-1]]
        if mode in ('rejoin','zero'):
            new = np.vstack((new, 2*(np.eye(N)[0]-np.eye(N)[-1]),
                             .5*(np.eye(N)[-1]-np.eye(N)[3])))
        b = np.eye(N)[3]-np.eye(N)[5 if mode=='split' else 0]
        if mode=='rejoin':
            b += np.eye(N)[2]-np.eye(N)[5]
        T = sorted(set(np.nonzero(D[E])[1])|set(np.flatnonzero(b)))
        H = terminal(new,T)
        s = len(T)
        Pi = np.eye(s)-np.ones((s,s))/s
        C = Pi@G[np.ix_(T,T)]@Pi
        delta = (new.T@new-D.T@D)[np.ix_(T,T)]
        S = np.linalg.pinv(C,hermitian=True)+delta
        S = Pi@S@Pi
        err = np.linalg.norm(S-H)
        assert err<1e-6
        tau = 1e-6
        inv = np.linalg.pinv(S+tau*Pi,hermitian=True)
        label = rng.uniform(size=s)
        averages = label.mean()+tau*inv@label
        goal = np.full(s,label.mean())
        if mode=='split':
            goal[0] = label[0]
            goal[1:] = label[1:].mean()
        assert np.linalg.norm(averages-goal)<.005
        # Dense component projection removes the small regularizer for this test.
        pseudo = np.linalg.pinv(S,rcond=1e-9,hermitian=True)
        x = pseudo@b[T]
        z = b.copy()
        z[T] -= delta@x
        a = np.zeros(len(D))
        a[E] = -D[E][:,T]@x
        g = D@np.linalg.pinv(new.T@new,hermitian=True)@b
        g[E] = 0
        f = D@G@z
        if mode=='zero':
            # Only new edges carry the demand. Use the exact zero target.
            assert np.linalg.norm(g)<1e-9
            hits = report(np.zeros_like(g),D,G,z,a,rng,zero=True)
            assert hits==0
            print("zero T=%d schur_error=%.2e flow_abs=%.2e raw=%.2e hits=%d" %
                  (s,err,np.linalg.norm(f+a),np.linalg.norm(f),hits))
            continue
        rel = np.linalg.norm(f+a-g)/np.linalg.norm(g)
        assert rel < 1e-5
        hits = report(g,D,G,z,a,rng)
        print("%s T=%d schur_error=%.2e flow_rel=%.2e raw/masked=%.2e hits=%d" %
              (mode,s,err,rel,np.linalg.norm(f)/np.linalg.norm(g),hits))


def combined():
    # Three unweighted paths. Exact interpolation at all shifted eigenvalues.
    I = np.eye(3)
    D = I[:-1]-I[1:]
    L = D.T@D
    delta = 2.**-25
    nodes = delta+np.array([0.,1.,3.])
    residue = np.array([-2*t*prod((t+u)/(t-u) for u in nodes if u != t)
                        for t in nodes])
    coef = np.outer(residue,residue)/(nodes[:,None]+nodes[None,:])

    def local(s):
        # Order root 1 then children 0 and 2. Triangular elimination.
        M = L+s*I
        V = I[:,[1,0,2]].copy()
        V[[0,2],0] = 1/(1+s)
        V /= np.sqrt(np.diag(V.T@M@V))
        assert np.linalg.norm(M@V@V.T-I)<1e-7
        return V
    front = [local(t+delta) for t in nodes]
    back = [[local(t+u+delta) for u in nodes] for t in nodes]

    def basis(family, left):
        # All directions are retained at the root for these tiny paths.
        root = np.column_stack([left@v[:,0] for v in family])
        return np.linalg.qr(root,mode='complete')[0]

    blocks = [front,front,sum(back,[])]
    U = []
    weights = []
    for i,j,l,r in product(range(3),repeat=4):
        U.append(reduce(np.kron,(front[l],front[r],back[i][j])))
        weights.extend([coef[i,l]*coef[j,r]]*27)
    U.append(np.ones((27,1)))
    weights.append(-1/(27*3*delta))
    U = np.column_stack(U)
    G = (U*weights)@U.T
    grad, bases = [], []
    for i in range(3):
        ops = [D if i==j else I for j in range(3)]
        grad.append(reduce(np.kron,ops))
        bases.append(reduce(np.kron,[basis(f,o) for f,o in zip(blocks,ops)]))
    grad = np.vstack(grad)
    W = np.zeros((54,54))
    for i,B in enumerate(bases):
        W[i*18:(i+1)*18,i*18:(i+1)*18] = B
    Z = ((W.T@grad@U)*weights)@U.T
    exact = np.linalg.pinv(grad.T@grad,hermitian=True)
    err = np.linalg.norm(G-exact,2)
    assert err < 1e-6 and np.linalg.norm(W@Z-grad@exact,2)<1e-6
    new = grad.copy()
    E = [0,1,2,3,4,5,6,7]  # One remaining edge across a face.
    new[E] = 0.
    b = np.eye(27)[0]-np.eye(27)[-1]
    T = sorted(set(np.nonzero(grad[E])[1])|{0,26})
    P = np.eye(len(T))-np.ones((len(T),len(T)))/len(T)
    S = np.linalg.pinv(P@((G+G.T)*.5)[np.ix_(T,T)]@P,hermitian=True,rcond=1e-10)
    change = -grad[E][:,T].T@grad[E][:,T]
    x = np.linalg.pinv(S+change,hermitian=True,rcond=1e-10)@b[T]
    z = b.copy()
    z[T] -= change@x
    a = np.zeros(len(grad))
    a[E] = -grad[E][:,T]@x
    c = Z@z+W.T@a
    target = new@np.linalg.pinv(new.T@new,hermitian=True)@b
    gap = np.linalg.norm(W@c-target)
    assert gap<1e-5,gap
    eta = .7
    s = np.count_nonzero(W,axis=1).max()
    mask = np.max(abs(W*c),axis=1)>=.75*eta/s
    hits = mask & (abs(W@c)>=.75*eta)
    assert np.all(hits[abs(target)>=eta]) and np.all(abs(target[hits])>=eta/2)
    print("combined columns=%d removed=%d inverse_error=%.2e flow_abs=%.2e hits=%d" %
          (U.shape[1],len(E),err,gap,hits.sum()))


if __name__ == '__main__':
    rng = np.random.default_rng(8411)
    rational()
    axis(511,rng)
    failures(rng)
    combined()
