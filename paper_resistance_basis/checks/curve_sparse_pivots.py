"""Small exact projections, proxy Schur approximation and all-direction tests."""
import numpy as np

from curve_cross_transfer import grid, norm
from curve_resistance_basis import build, data
from curve_terminal_particles import pinv, sqrt_psd, schur


def lap(weights):
    return np.diag(weights.sum(axis=0))-weights


def outer(s, d2, batch, alpha, rng):
    n = len(s)
    other = np.setdiff1d(np.arange(n), batch)
    c = np.maximum(0., -s)
    lev = c[np.ix_(other, batch)]*d2[np.ix_(other,batch)]
    mu = lev.sum(axis=1)
    # Exact pointwise identity for a simultaneous probe.
    y = rng.standard_normal(n)
    a = np.zeros(n)
    a[batch] = 1.
    val = -s@(a*y*y)+2*y*(s@(a*y))-y*y*(s@a)
    expected = np.sum(c[np.ix_(other,batch)]*(y[other,None]-y[batch])**2,axis=1)
    assert np.allclose(val[other], expected, atol=1.e-7)
    p = np.minimum(1., alpha*lev)
    hit = 1.-np.prod(1.-p,axis=1)
    marker = np.minimum(1., alpha*mu*rng.uniform(1.,1.2,len(other)))
    assert np.all(hit <= marker+1.e-8)
    pick = rng.random(p.shape) < p
    forced = pick.any(axis=1)
    extra = (marker-hit)/np.maximum(1.-hit,1.e-15)
    keep = forced | (rng.random(len(other)) < extra)
    chosen = np.sort(np.r_[batch,other[keep]])
    w = c[np.ix_(other,batch)]*pick/np.where(p>0,p,1.)
    c[np.ix_(other,batch)] = w
    c[np.ix_(batch,other)] = w.T
    proxy = lap(c)
    sc = np.zeros_like(s)
    if len(chosen)>1:
        sc[np.ix_(chosen,chosen)] = schur(s,chosen)
    inv = pinv(s)
    err = (s-sc)[:,batch]
    # Loewner comparison on every linear combination, not just individual columns.
    assert norm(err.T@inv@err-err[batch]) < 2.e-6
    residual = (s-proxy)[:,batch]
    assert np.linalg.eigvalsh(residual.T@inv@residual-err[batch]).min() > -2.e-6
    assert norm((sc@inv@err)) < 1.e-6
    return sc,len(other)-sum(keep)


def trial(label,f,rng,chain=None,alpha=14.):
    n = len(f)
    l = f@f.T
    inv = pinv(l)
    sq = sqrt_psd(inv)
    dist = np.diag(inv)[:,None]+np.diag(inv)-2*inv
    if chain is None:
        chain,_,_ = build(l,dist,rng,threshold=8.)
    w, y, yh = (np.zeros((n,n-1)) for _ in range(3))
    order, scales, groups, edges = [], [], [], []
    omitted, rounds, bound = 0,0,0.
    for active,nxt in zip(chain,chain[1:]):
        if active == nxt:
            continue
        a,_,h,s,_,_ = data(l,dist,active)
        u = np.flatnonzero(np.isin(a,sorted(active-nxt)))
        offset = len(order)
        ids = offset+np.arange(len(u))
        scale = 1/np.sqrt(np.diag(s)[u])
        order.extend(a[u])
        scales.extend(scale)
        groups.append(ids)
        w[:,ids] = h[:,u]*scale
        y[np.ix_(a,ids)] = s[:,u]*scale
        left = np.arange(len(u))
        while len(left):
            rounds += 1
            sc,removed = outer(s,dist[np.ix_(a,a)],u[left],alpha,rng)
            omitted += removed
            # Use perturbations and remove a few tiny edges with bounded trace.
            c = np.maximum(-sc,0.)
            jitter = rng.uniform(-.004,.004,c.shape)
            c *= 1+(jitter+jitter.T)/2
            budget = .004
            for v,z in zip(*np.where(np.triu(c,1)>0)):
                price = c[v,z]*dist[a[v],a[z]]
                if price <= budget:
                    budget -= price
                    c[v,z] = c[z,v] = 0.
            sparse = lap(c)
            root = sqrt_psd(pinv(sc))
            assert norm(root@(sparse-sc)@root)<.00801
            deg = (c[u[left]]>0).sum(axis=1)
            perm = left[np.argsort(deg)]
            done,left = np.split(perm,[(len(left)+1)//2])
            yh[np.ix_(a,ids[done])] = sparse[:,u[done]]*scale[done]
            bound += norm(sq@(yh[:,ids[done]]-y[:,ids[done]]))**2
            for j in done:
                v = u[j]
                for z in np.flatnonzero(c[v]>0):
                    edges.append((a[v],a[z],c[v,z],ids[j],scale[j]))
    assert norm(y-l@w)<2.e-6
    rho = norm(sq@(yh-y))
    assert rho*rho <= bound+1.e-8
    assert np.max(abs(yh.sum(axis=0)))<1.e-7
    assert np.all((yh>1.e-10).sum(axis=0)==1)
    fh = np.zeros((n,len(edges)))
    v = np.zeros((len(edges),n-1))
    for j,(a,b,c,i,scale) in enumerate(edges):
        fh[a,j],fh[b,j] = np.sqrt(c),-np.sqrt(c)
        v[j,i] = scale*np.sqrt(c)
    assert norm(fh@v-yh)<1.e-7 and norm(v)<2
    assert norm(sq@fh)**2 <= 3*rounds
    g = w.T@y
    gh = np.zeros_like(g)
    for block in groups:
        gh[np.ix_(block,block)] = yh[np.ix_(np.array(order)[block],block)]*np.array(scales)[block,None]
    gh = (gh+gh.T)/2
    assert norm(gh-g)<=2*rho+1.e-7
    # Proxy sensing matrix. Restrict the solution to a common support and
    # measure actual worst-case losses on the whole terminal space.
    term = np.sort(rng.choice(n,min(7,n),replace=False))
    raw = np.eye(n)[:,term[1:]]-np.eye(n)[:,term[0],None]
    b = raw@np.linalg.inv(sqrt_psd(raw.T@inv@raw))
    x = np.linalg.solve(g,w.T@b)
    m = sq@yh
    rows = np.flatnonzero(np.linalg.norm(x,axis=1)>.04)
    sol = np.zeros_like(x)
    sol[rows] = np.linalg.lstsq(m[:,rows],sq@b,rcond=None)[0]
    worst = norm(sq@(fh@v@sol-b))
    err = norm(sol-x)
    assert worst <= norm(g)**.5*err+rho*norm(sol)+1.e-6
    assert norm(v@sol) <= 2*norm(sol)+1.e-7
    quad = norm(sol.T@gh@sol-np.eye(b.shape[1]))
    assert quad <= 2*rho*norm(sol)**2+norm(g)*err*(norm(x)+norm(sol))+1.e-6
    spectral = np.linalg.svd(sq@yh,compute_uv=False)**2
    print(f"{label:18} rounds={rounds} omitted={omitted} max_edges={max((v!=0).sum(axis=0))} "
          f"rho={rho:.4f} spectrum={spectral.min():.4f}..{spectral.max():.4f} "
          f"support={len(rows)}/{n-1} lift={norm(v@sol)**2:.4f} residual={worst:.4f} gram_err={quad:.4f}")


if __name__ == "__main__":
    rng = np.random.default_rng(18075)
    points,edges,f = grid(4)
    trial("unit_grid",f,rng)
    keep = [i for i,(u,v) in enumerate(edges) if not(u[0]==1 and v[0]==2 and u[1:]!=(0,0))]
    trial("single_bridge",f[:,keep],rng)
    trial("weighted_bridge",f[:,keep]*2.**rng.uniform(-2,2,len(keep)),rng)
    trial("path",np.diff(np.eye(44),axis=1),rng)
    k,h = 4,32
    n = k*(h+1)+1
    eye, cols = np.eye(n), []
    for i in range(k):
        for j in range(h):
            a = eye[k+h*i+j]
            cols.extend([(eye[i]-a)/np.sqrt(h),a-eye[-1]])
    trial("private_branches",np.array(cols).T,rng,
          [set(range(n)),set(range(k,n)),{n-1}],alpha=6.)
    chain = [set(range(i,26)) for i in range(26)]
    trial("serial_path",np.diff(np.eye(26),axis=1),rng,chain)
