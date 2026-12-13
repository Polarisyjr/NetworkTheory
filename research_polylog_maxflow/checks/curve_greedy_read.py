"""Check greedy interval energy charges and signed column sampling."""
import numpy as np


def packet_law(layers, K):
    # Dense reference for the transition law on paths with fixed input.
    B = abs(layers[0])
    for mat in layers[1:]:
        B = abs(mat)@B
    C = 2*K
    assert np.linalg.norm(B, 2) <= K+1e-10
    w,v = np.ones(B.shape[0]),np.ones(B.shape[1])
    for _ in range(16):
        w,v = 1+B@v/C,1+B.T@w/C
    assert np.all(B@v<=C*w) and np.all(B.T@w<=C*v)
    data = []
    a = w
    for mat in layers[::-1]:
        prev = abs(mat).T@a
        P = abs(mat)*a[:,None]/np.where(prev>0,prev,1)
        data.append((np.cumsum(P,axis=0),np.sign(mat)))
        a = prev
    start = a/(C*v)
    second = C*(B@v)/w
    assert second.max() <= C*C+1e-9
    return data[::-1],start,C*v,w


def sample(law,z,rng):
    layers,start,scale,w = law
    ids = np.arange(z.size)
    live = rng.random(z.size)<start
    signs = np.ones(z.size)
    for cdf,sgn in layers:
        pos = (rng.random(z.size)[None,:]>cdf[:,ids]).sum(axis=0)
        pos = np.minimum(pos,sgn.shape[0]-1)
        signs *= sgn[pos,ids]
        ids = pos
    return np.bincount(ids,weights=z*signs*scale*live/w[ids],minlength=w.size)


def walk(A,T,x,K,theta,rng):
    M = A@T
    D = 2.**np.ceil(np.log2(max(1.,K**4)))
    g = A@np.linalg.lstsq(A,x,rcond=None)[0]
    E = g@g
    b = A.T@x
    assert np.linalg.norm(b)<=K*np.sqrt(E)+1e-8
    u = np.zeros(A.shape[1])
    first = T.T@b
    blocks,us,rs,ds = [],[u.copy()],[g.copy()],[]
    active = first.copy()
    # Bounded errors replace actual packet calls in the long adaptive run.
    xi = theta/(64*24)
    active += rng.uniform(-xi,xi,len(active))
    merged,total,levels = 0,0,{}
    hs = []
    for i in range(20000):
        r = g-A@u
        true = M.T@r
        h = max(abs(true))
        assert np.max(abs(active-true))<=theta/64
        j = np.argmax(abs(active))
        if abs(active[j])<=.75*theta:
            assert h <= theta
            break
        a = active[j]/(4*D)
        assert a*true[j]>=.5*abs(a)*h and h/(8*D)<=abs(a)<=h/(2*D)
        hs.append(h)
        w = a*T[:,j]
        u += w
        l = 0
        while blocks and blocks[-1][0]==l:
            _,old,values = blocks.pop()
            active += values
            w = w+old
            l += 1
        assert np.linalg.norm(w-(u-us[1+i-2**l]))<1e-10
        values = M.T@(A@w)+rng.uniform(-xi,xi,len(active))
        active -= values
        blocks.append((l,w,values))
        merged += 1
        total += w@w
        levels[l] = levels.get(l,0)+w@w
        rn = g-A@u
        drop = r@r-rn@rn
        assert drop>=h*h/(16*D)
        ds.append(drop)
        rs.append(rn)
        us.append(u.copy())
    else:
        raise AssertionError("too many steps")
    lengths = np.arange(len(ds),0,-1)
    uarr,rarr = np.array(us),np.array(rs)
    down = np.cumsum([0]+ds)
    peak,coef = 0,0
    for i in range(len(ds)):
        den = down[i+1:]-down[i]
        a = np.sum((rarr[i+1:]-rarr[i])**2,axis=1)
        b2 = np.sum((uarr[i+1:]-uarr[i])**2,axis=1)
        assert np.all(a<=10*den+1e-9)
        assert np.all(b2<=K*K*a+1e-9)
        peak = max(peak,max(a/den))
        coef = max(coef,max(b2/den))
    assert max(levels.values())<=10*K*K*E
    assert len(ds)<=64*D*E/theta**2
    print("norm_input=%.2e projection_sq=%.4g steps=%d rising=%d intervals=%d max_net/drop=%.3f max_coef/drop=%.3f blocks_sq=%.4g" %
          (np.linalg.norm(x),E,len(ds),sum(np.diff(hs)>0),sum(lengths),peak,coef,total))
    return u


def cycle():
    # Dyadic orthonormal differences on a ring.
    n = 16
    cols = []
    for h in (1,2,4,8):
        for j in range(0,n,2*h):
            v = np.zeros(n)
            v[j:j+h] = 1/np.sqrt(2*h)
            v[j+h:j+2*h] = -1/np.sqrt(2*h)
            cols.append(v)
    A = np.column_stack(cols)
    # Add redundancy and mix neighboring directions.
    A = np.column_stack((A,.35*A[:,1::2]))
    T = A.T.copy()
    T[1:,:] += .09*A[:,:-1].T
    # Project the coefficient vectors to the image for (1).
    T = np.linalg.pinv(A)@A@T
    K = max(np.linalg.norm(abs(A),2), np.linalg.norm(abs(T),2),1.)
    return A,T,K


def run():
    rng = np.random.default_rng(358)
    A,T,K = cycle()
    x = rng.normal(size=A.shape[0])
    x -= np.mean(x)
    x /= np.linalg.norm(x)
    u = walk(A,T,x,K,.32,np.random.default_rng(2026))
    other = walk(A,T,x+2**17,K,.32,np.random.default_rng(2026))
    assert np.linalg.norm(u-other)<1e-6
    law = packet_law((A,A.T,T.T),K**3)
    target = T.T@A.T@A@u
    # Simulate one packet per column in each independent trial.
    size = 12000
    trials = np.array([sample(law,u,rng) for _ in range(size)])
    sd = trials.std(axis=0)/np.sqrt(size)
    err = abs(trials.mean(axis=0)-target)
    assert np.all(err<6*sd+1e-8)
    print("packet_trials=%d max_mean_error=%.4f max_standardized=%.3f" %
          (size,max(err),max(err/(sd+1e-10))))
    for n in [5,17,65,257]:
        h = np.r_[1.,np.ones(n-1)/np.sqrt(n-1)]
        A = np.column_stack((np.eye(n),h))
        y = np.r_[0.,np.ones(n-1)]
        g = y-h*(h@y)/3
        assert np.max(abs(A@A.T@g-y))<1e-10
        assert abs(g[0]+np.sqrt(n-1)/3)<1e-10
        assert np.allclose(A@np.eye(n+1,n),np.eye(n))
        print("star n=%d hidden_peak=%.4f selected_inverse_norm=1" % (n,abs(g[0])))


if __name__ == '__main__':
    run()
