"""Small dense checks. Long degree-two strings are condensed by series addition."""
from itertools import product
import numpy as np


def graph(x, fixed):
    a = len(x)
    height = 128*a**3
    edges, pins = [], []
    def add(u, v):
        edges.append((u, v))

    for i in range(1, a+1):
        add((i-1,0,0), (i,0,0))
        add((0,i,1), (0,i-1,1))
    for i in range(1, a+1):
        pins.append(len(edges))
        for j in range(a):
            add((i,j,0), (i,j+1,0))
    for j in range(1, a+1):
        pins.append(len(edges))
        for i in range(a):
            add((i+1,j,1), (i,j,1))
    t = len(edges)
    add((0,0,1), (0,0,0))
    resist = [1]*t+[1 if fixed else height]
    for i,j in product(range(a),repeat=2):
        if fixed or x[i,j]:
            add((i+1,j+1,0), (i+1,j+1,1))
            resist.append(height*(1 if x[i,j] else 4))
    verts = sorted({p for e in edges for p in e})
    ix = {v:i for i,v in enumerate(verts)}
    inc = np.zeros((len(ix),len(edges)))
    for i,(u,v) in enumerate(edges):
        inc[ix[u], i], inc[ix[v], i] = 1,-1
    assert np.max(abs(inc).sum(axis=1)) <= 3
    return inc[1:], np.array(resist,dtype=float), pins, t, height


def check_ports(x, fixed):
    inc,h,pins,t,H = graph(x, fixed)
    paths = np.rint(np.linalg.solve(inc[:,:t+1],-inc[:,t+1:]))
    assert not np.any(inc[:,:t+1]@paths+inc[:,t+1:])
    assert np.all(paths[-1]==1)
    # Independent grounded Laplacian, before revealing any path factors.
    weighted = inc/h
    kp = np.eye(len(pins))-weighted[:,pins].T@np.linalg.solve(
        weighted@inc.T, weighted[:,pins])
    s = paths[pins]
    a = len(x)
    y = H*kp
    if fixed:
        target = .25+.75*x
        b = paths*np.sqrt(H/h[t+1:])
        s = s*np.sqrt(H/h[t+1:])
    else:
        b = paths[:-1]
        target = x
    m = np.eye(b.shape[1])+b.T@b/H
    if not fixed:
        r = np.linalg.solve(m,np.ones(len(m)))
        z = s@r/np.sqrt(1+r.sum())
        y = y + np.outer(z,z)
    algebra = abs(y-s@np.linalg.solve(m,s.T)).max()
    assert algebra < 2e-5
    err = abs(y[:a,a:]-target).max()
    assert err < (1/20 if fixed else 1/31)
    assert np.array_equal(y[:a,a:]>.5, x)
    return algebra, err


def check_dynamic(rng):
    # Three shared paths. The last two have identical incidence on the chords.
    a = 6
    inc,_,_,t,H = graph(np.ones((a,a)),True)
    paths = np.rint(np.linalg.solve(inc[:,:t+1],-inc[:,t+1:]))
    # Split the root edge in two. Promote a bus edge as well.
    b = paths[1:-1]
    d = paths[[0,-1,-1]]
    n = b.shape[1]
    u = np.ones(len(b))*2
    v = np.ones(n)*H/2
    w = np.sqrt(u[:,None]/v)*abs(b)
    assert np.linalg.norm(w,2) <= .5
    ht,hn,he = u.copy(),v.copy(),np.array([H,1.,H*1e6])
    worst = np.zeros(4)
    for step in range(51):
        arr, hi = ((ht,1.),(hn,1e4),(he,1e6))[step%3]
        j = rng.integers(len(arr))
        arr[j] = (u[j] if step%3==0 else H)*2**rng.uniform(
            0 if step%3==1 else -12,np.log2(hi))
        V = np.sqrt(ht[:,None]/hn)*b
        R = np.sqrt(he[:,None]/hn)*d
        p = np.vstack([V,np.eye(n)])
        mi = np.linalg.inv(p.T@p)
        l = np.linalg.cholesky(np.eye(3)+R@R.T)
        U = np.linalg.inv(l)
        f = U@R
        g = U@U.T+f@mi@f.T
        eig = np.linalg.eigvalsh(g)
        assert .8-1e-7 < eig[0] <= eig[-1] < 1+1e-7
        A = np.vstack([p@mi@f.T,-U.T])
        q = np.eye(len(p)+3)
        q[:-3,:-3] = p@mi@p.T
        q -= A@np.linalg.solve(g,A.T)
        qr,_ = np.linalg.qr(np.vstack([p,R]),mode='reduced')
        z = rng.normal(size=3)
        y = np.sqrt(he)*(U.T@z)
        mass = 0.
        for ids in np.array_split(np.arange(n),5):
            tree = (d[:,ids]/hn[ids])@d[:,ids].T
            mass = max(mass,abs(y@tree@y-np.linalg.norm(f[:,ids].T@z)**2))
        trunc = sum(np.linalg.matrix_power(-V.T@V,i) for i in range(6))
        worst = np.maximum(worst, [abs(q-qr@qr.T).max(),mass,
                                    abs(g-A.T@A).max(),np.linalg.norm(mi-trunc,2)])
    assert worst.max() < 2e-6
    return worst


def packets(rng):
    # Enumerate paths for a finite inverse series. Column path probabilities
    # stay fixed when the actual weights change.
    w = np.array([[.22,.14,0],[0,.14,.16],[.12,0,.15]])
    assert np.linalg.norm(w,2)<.5
    C = 4
    env = sum(np.linalg.matrix_power(w.T@w,i) for i in range(4))
    a = np.linalg.solve(np.eye(3)-env/C,np.ones(3))
    b = np.array([.8,-.4,.03])
    c = np.array([.04,.7,-.5])
    peak = 0
    for _ in range(20):
        V = w*rng.uniform(-1,1,w.shape)
        mean = np.zeros_like(V)
        second = np.zeros_like(V)
        prob = np.zeros(3)
        for j in range(3):
            states = [(j,1.,1.)]
            for step in range(7):
                if step%2==0:
                    for i,bound,val in states:
                        p = bound*a[i]/(C*a[j])
                        sample = C*a[j]/a[i]*(val/bound)*(-1)**(step//2)
                        prob[j] += p
                        mean[i,j] += p*sample
                        second[i,j] += p*sample**2
                upper,cur = (w,V) if step%2==0 else (w.T,V.T)
                states = [(h,bound*upper[h,i],val*cur[h,i])
                          for i,bound,val in states for h in range(3) if upper[h,i]]
        ref = sum(np.linalg.matrix_power(-V.T@V,i) for i in range(4))
        assert prob.max()<=1 and np.max(abs(mean-ref))<1e-12
        assert second.sum(axis=1).max()<=C*C
        # First draw j with probability proportional to b_j squared.
        pj = b**2/(b@b)
        var2 = (c**2)@second@(b**2/pj)
        assert (c@ref@b)**2<=var2<=C*C*(b@b)*(c@c)
        peak = max(peak,var2/((b@b)*(c@c)))
    return peak


if __name__ == '__main__':
    rng = np.random.default_rng(314159)
    for a in [2,4,6,8,12]:
        matrices = (product([0,1],repeat=a*a//4) if a<=4 else
                    rng.integers(0,2,(12,a*a//4)))
        xs = []
        for bits in matrices:
            z = np.asarray(bits).reshape(a//2,a//2)
            xs.append(np.kron(z,np.eye(2))+np.kron(1-z,1-np.eye(2)))
        for fixed in [False,True]:
            check = np.max([check_ports(x,fixed) for x in xs],axis=0)
            print('a=%d fixed=%d cases=%d scaled_solve=%.2g decode=%.3g'
                  % (a,fixed,len(xs),*check))
    print('51 updates, projector=%.2g mass=%.2g Gram=%.2g series=%.2g'
          % tuple(check_dynamic(rng)))
    print('20 packet laws, max normalized second moment=%.5f (bound 16)' % packets(rng))
