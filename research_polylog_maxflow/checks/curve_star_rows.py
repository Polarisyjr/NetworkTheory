"""Dense conditional tests. Not an implementation of the fast SV sparsifier."""
import numpy as np
from curve_cross_transfer import grid, norm
from curve_terminal_particles import pinv, sqrt_psd
from curve_resistance_basis import build, data


def adj(l):
    c = -l.copy()
    np.fill_diagonal(c,0.)
    return c


def biased(l, ids, d, rng):
    n = len(l)
    rest = np.setdiff1d(np.arange(n),ids)
    c = adj(l)
    aw = c[np.ix_(ids,ids)]
    ac = c[np.ix_(ids,rest)]
    cc = c[np.ix_(rest,rest)]
    li = l[np.ix_(rest,rest)]
    k = aw+ac@np.linalg.solve(li,ac.T)
    b = np.full(len(ids),.0001)
    b[d] = 1.
    target = b[:,None]*k
    if not len(rest):
        return target,k
    omega = 1.e-10
    z = np.linalg.solve(li,ac.T@b+omega)
    z = np.round(z,14)
    extra = li@z-ac.T@b
    assert min(extra)>0. and max(extra)<2*omega
    incoming = b[:,None]*ac
    incoming[rng.integers(len(ids))] += extra
    outgoing = z[:,None]*ac.T
    internal = z[:,None]*cc
    h = z*np.diag(li)
    assert np.allclose(incoming.sum(axis=0)+internal.sum(axis=0),h)
    assert np.allclose(outgoing.sum(axis=1)+internal.sum(axis=1),h)
    net = b[:,None]*aw+incoming@np.linalg.solve(np.diag(h)-internal,outgoing)
    assert np.sum(abs(net-target)) < 3*n*omega+1.e-9
    return net,k


def sv_step(a,eps):
    # M -> M + eps (M M^T M - M) has the required two defects.
    x = np.sqrt(a.sum(axis=1))
    y = np.sqrt(a.sum(axis=0))
    m = a/x[:,None]/y
    e = eps*(m@m.T@m-m)
    r = (m+e)*x[:,None]*y
    assert min(r.ravel()) >= -1.e-10
    assert np.allclose(a.sum(axis=1),r.sum(axis=1))
    assert np.allclose(a.sum(axis=0),r.sum(axis=0))
    eye = np.eye(len(a))
    gram = np.block([[eps*(eye-m@m.T), e],[e.T,eps*(eye-m.T@m)]])
    assert np.linalg.eigvalsh(gram).min() > -1.e-9
    return r


def flow_table(l,rng,alpha,seq,inv,dist):
    n = len(l)
    sq = sqrt_psd(inv)
    y = np.zeros((n,n-1))
    yh = y.copy()
    tcost = np.zeros(n-1)
    energy = np.zeros(n-1)
    scale_bound = np.zeros(n-1)
    op_bound, pos, trace, high, discarded = 0.,0,0.,0.,0
    for active,nxt in zip(seq,seq[1:]):
        if active == nxt:
            continue
        ids, _, _, s, _, _ = data(l,dist,active)
        u = np.flatnonzero(np.isin(ids,list(active-nxt)))
        scale = 1/np.sqrt(np.diag(s)[u])
        cols = pos+np.arange(len(u))
        pos += len(u)
        y[np.ix_(ids,cols)] = s[:,u]*scale
        left = np.arange(len(u))
        while len(left):
            d = u[left]
            w,k = biased(l,ids,d,rng)
            high = max(high,max(np.diag(k)[d]/np.diag(s)[d]))
            assert norm(np.diag(np.diag(l)[ids])-k-s) < 1.e-6
            eps = .002
            out = sv_step(w,eps)
            test = np.zeros((n,len(d)))
            test[ids] = (np.diag(out.sum(axis=1))-out.T)[:,d]*scale[left]
            assert norm(sq@(test-y[:,cols[left]])) < 4*eps+1.e-6
            # Aggregate leverage and resample directed items with the original R.
            a = out[d].copy()
            a[np.arange(len(d)),d] = 0.
            r = dist[np.ix_(ids[d],ids)]
            exact = (k[d]*r).sum()
            assert (a*r).sum() <= (1+2*eps)*(w*dist[np.ix_(ids,ids)]).sum()+1.e-6
            assert (a*r).sum() <= (1+2*eps)*(exact+.0002*n)+1.e-5
            p = np.minimum(1.,alpha*a*r)
            keep = rng.random(p.shape)<p
            ap = np.where(keep,a/np.where(p,p,1.),0.)
            discarded += np.sum((p>0)&~keep)
            score = (ap*r).sum(axis=1)+keep.sum(axis=1)/alpha
            perm = np.argsort(score)
            take = perm[:(len(perm)+1)//2]
            new = left[perm[len(take):]]
            j = cols[left[take]]
            local = -ap[take].T*scale[left[take]]
            local[d[take],np.arange(len(take))] += ap[take].sum(axis=1)*scale[left[take]]
            yh[np.ix_(ids,j)] = local
            tcost[j] = (ap[take]*np.sqrt(r[take])).sum(axis=1)*scale[left[take]]
            energy[j] = ap[take].sum(axis=1)*scale[left[take]]**2
            scale_bound[j] = (ap[take]*r[take]).sum(axis=1)
            op_bound += norm(sq@(yh[:,j]-y[:,j]))**2
            trace += scale_bound[j].sum()
            left = new
    err = norm(sq@(yh-y))
    assert err**2 <= op_bound+1.e-8 and err<.55
    assert max(energy) <= 2 and np.all(tcost**2 <= energy*scale_bound+1.e-7)
    assert np.allclose(yh.sum(axis=0),0)
    trans = np.linalg.solve(y.T@inv@y,y.T@inv)
    delta = np.eye(n-1)-trans@yh
    assert norm(delta)<1
    actual = np.linalg.solve(yh.T@inv@yh,yh.T@inv)
    partial = sum(np.linalg.matrix_power(delta,j) for j in range(6))
    assert norm(actual-partial@trans) <= norm(trans)*norm(delta)**6/(1-norm(delta))+1.e-6
    return y,yh,energy,err,discarded,high,trace


def trial(name,f,rng,seq=None):
    l = f@f.T
    n = len(l)
    inv = pinv(l)
    dist = np.diag(inv)[:,None]+np.diag(inv)-2*inv
    np.fill_diagonal(dist,0.)
    if seq is None:
        seq,_,_ = build(l,dist,rng,threshold=8.)
    tables = [flow_table(l,rng,rate,seq,inv,dist) for rate in (20,80,320,1280)]
    y,_,_,err,skipped,high,trace = tables[0]
    b = np.zeros(n)
    b[:7] = [1.,-.5,-.25,-.125,-.0625,-.03125,-.03125]
    x = np.linalg.lstsq(y,b,rcond=None)[0]
    out = np.zeros(n)
    cost = 0.
    size = 0
    upper = 0.
    bands = np.floor(np.log2(np.maximum(abs(x),1.e-14)))
    for j in np.unique(bands):
        use = np.where(bands==j)[0]
        v = x[use]
        assert len(v)*(v@v)<=4*np.sum(abs(v))**2+1.e-12
        idx = min(3,int(4*norm(v)/norm(x)))
        _,yh,en,bound,_,_,_ = tables[idx]
        out += yh[:,use]@v
        cost += en[use]@(v*v)
        size += np.sum(yh[:,use]<0.)
        upper += bound*norm(v)
    residual = b-out
    sq = sqrt_psd(inv)
    assert norm(sq@residual) <= upper+1.e-7
    assert cost <= 2*x@x
    # Exact trace and covariance after resampling on a residual-terminal basis.
    u = np.flatnonzero(abs(residual)>1.e-13)
    if len(u)>1:
        c = np.eye(n)[:,u[1:]]-np.eye(n)[:,u[0],None]
        basis = c@np.linalg.inv(sqrt_psd(c.T@inv@c))
        z = basis.T@inv@residual
        prob = np.minimum(1.,7*z*z/(z@z))
        var = z*z*(1/np.where(prob>0,prob,1.)-1.)
        vv = sq@basis
        cov = (vv*var)@vv.T
        assert norm(cov) <= z@z/7+1.e-8
        assert np.trace(cov) <= len(u)*(z@z)/7+1.e-8
    print(f"{name:18} self/exit={high:.2f} skipped={skipped} trace={trace:.2f} "
          f"op_err={err:.4f} used={size} energy_ratio={cost/(b@inv@b):.4f} "
          f"residual_ratio={residual@inv@residual/(b@inv@b):.6f}")


def lower(h):
    # Hitting any subset is symmetric; project onto the largest allowed support.
    eye = np.eye(h+2)
    f = np.column_stack(((eye[0,None]-eye[1:-1]).T/np.sqrt(h),(eye[1:-1]-eye[-1]).T))
    l = f@f.T
    inv = pinv(l)
    b = l[:,0]
    sub = (eye[:h//2+1]-eye[-1]).T
    approx = sub@np.linalg.solve(sub.T@inv@sub,sub.T@inv@b)
    err = (b-approx)@inv@(b-approx)
    assert err >= 1/(8*h)-1.e-9
    print(f"branches={h:3} missing={h//2:3} scaled_best_squared_error={err*h:.6f}")


if __name__ == "__main__":
    rng = np.random.default_rng(76614)
    pts,edges,f = grid(4)
    keep = [j for j,(u,v) in enumerate(edges) if not(u[0]==1 and v[0]==2 and u[1:]!=(0,0))]
    trial("unit_grid",f,rng)
    trial("single_bridge",f[:,keep],rng)
    trial("weighted_bridge",f[:,keep]*2.**rng.uniform(-2,2,len(keep)),rng)
    path = np.diff(np.eye(36),axis=1)
    path[:,::2] *= 16
    trial("heavy_return",path,rng)
    for h in (8,32,128,256):
        lower(h)
