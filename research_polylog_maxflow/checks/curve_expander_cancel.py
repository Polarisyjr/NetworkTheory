"""Check the sparse iteration, including K(2,n) with the actual volume rule."""
import numpy as np


def keep(y,d,H):
    idx = np.argsort(-abs(y))
    total = np.cumsum(d[idx])
    if total[-1]<H:
        return y.copy()
    cutoff = abs(y[idx[np.searchsorted(total,H)]])
    return y*(abs(y)>cutoff)


def complete_two(n,large,eps):
    # Two equal-weight edges from leaf 0 to hubs A and B. The state has
    # only three entries. Untouched leaves stay zero throughout.
    H = 1025*64
    assert H+64<=4*n/16
    x = np.array([large+eps,large-eps])
    v = np.zeros(3)
    d = np.array([2,n,n])
    for _ in range(64):
        err = x-v[0]+v[1:]
        y = v+.5*np.r_[err.sum(),-err]/d
        v = keep(y,d,H)
        assert np.all(v[1:]==0)
    residual = np.linalg.norm(x-v[0]+v[1:])
    # Exact cycle component splits the compensating hub current evenly.
    ref = abs(eps)*np.sqrt(2*(1-1/n))
    assert ref<=residual+1e-9 and residual<=32*ref+1e-8
    print("K2,%d H=%d raw=%.4g residual=%.6g optimum=%.6g" %
          (n,H,np.linalg.norm(x),residual,ref))


def small(rng):
    n = 160
    # Dense numerical reference. Reduced support caps stress truncation.
    pairs = [(i,(i+d)%n) for d in (1,11,32,47) for i in range(n)]
    B = np.eye(n)[[i for i,j in pairs]]-np.eye(n)[[j for i,j in pairs]]
    w = rng.uniform(1,2,len(B))
    peak,cuts,head = 0,0,0
    for j in range(14):
        w[rng.integers(len(w))] = rng.uniform(1,2)
        A = B*np.sqrt(w[:,None])
        d = (A*A).sum(0)
        D = np.sqrt(d)
        K = (A/D).T@(A/D)
        gamma = np.linalg.eigvalsh(K)[1]
        p = np.zeros(n)
        p[rng.choice(n,2,replace=False)] = [2.**19,-2.**18]
        x = A@p
        x[rng.choice(len(x),3,replace=False)] += rng.normal(size=3)
        opt = np.linalg.lstsq(A,x,rcond=None)[0]
        opt -= opt[np.argsort(opt)[np.searchsorted(np.cumsum(d[np.argsort(opt)]),
                                                    d.sum()/2)]]
        expected = np.linalg.norm(x-A@opt)
        h = 32*w[x!=0].sum()/gamma
        tau = (abs(opt)[np.argsort(-abs(opt))[np.searchsorted(
            np.cumsum(d[np.argsort(-abs(opt))]),h)]] if h<d.sum() else 0.)
        z = np.clip(opt,-tau,tau)
        assert np.linalg.norm(z*D)<=2*expected/np.sqrt(gamma)+1e-7
        for cap in (.18*d.sum(),2*d.sum()):
            v = np.zeros(n)
            for _ in range(360):
                y = v+.5*(A.T@(x-A@v))/d
                v = keep(y,d,cap)
                cuts += int(np.any(v!=y))
                h0 = d[p!=0].sum()
                assert np.linalg.norm((v-p)*D)<=(1+np.sqrt(h0/(cap-h0)))*np.linalg.norm((y-p)*D)+1e-8
            cost = np.linalg.norm(x-A@v)/expected
            head = max(head,np.count_nonzero(v) if cap<d.sum() else 0)
            peak = max(peak,cost)
            assert cost<2.
    print("weighted versions=14 cuts=%d max_head=%d worst_residual/optimum=%.5f" %
          (cuts,head,peak))


if __name__ == '__main__':
    complete_two(350000,2.**23,0)
    complete_two(350000,2.**23,1)
    small(np.random.default_rng(1139))
