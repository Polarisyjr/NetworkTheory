"""Dense checks of the fixed linear operator, with deliberate cuts and retries."""
import numpy as np

from curve_cross_transfer import grid, norm
from curve_resistance_basis import build, data
from curve_terminal_particles import pinv, sqrt_psd


def components(c):
    labels = np.full(len(c), -1, dtype=int)
    for i in range(len(c)):
        if labels[i] != -1:
            continue
        labels[i] = i
        stack = [i]
        while stack:
            v = stack.pop()
            nxt = np.flatnonzero((c[v] > 0) & (labels < 0))
            labels[nxt] = i
            stack.extend(nxt)
    return labels


def batch(s, a, b, scale, split, rng, stats, cutoff):
    # Proxy equals the exact restricted graph X, without sparse preprocessing.
    k = np.maximum(-s, 0.)
    np.fill_diagonal(k, 0.)
    origins = np.isin(np.arange(len(s)), b)
    rows = origins[:, None]*k
    c = rows+rows.T
    mu = c.sum(axis=1)
    d = np.diag(s)
    half = split[a]
    cut = half[:, None] != half
    for attempt in [True, False]:
        inner = np.where(cut, 0., c) if attempt else c.copy()
        inner[inner<1.e-14] = 0.
        h = inner.sum(axis=1)
        allowed = (h > 0.) & (2*h >= mu)
        label = components(inner)
        same = label[:, None] == label
        keep = allowed[:, None] & allowed & same
        lost = (k*(~keep)).sum(axis=1)
        # Reuse a single bank of signs, fixed before seeing the demand.
        count = 4096
        codes = rng.choice([-1.,1.], (len(s), count))[label]
        m = codes@codes.T/count
        gamma = abs(m-same).max()
        g = codes*allowed[:, None]
        estimate = (g*(s@g)).mean(axis=1)
        assert np.all(abs(estimate[allowed]-lost[allowed]) <= gamma*d[allowed]+1.e-8)
        chosen = origins & allowed & (estimate <= cutoff*d)
        if 2*chosen.sum() >= len(b):
            break
        stats['fallback'] += 1
    t = np.flatnonzero(chosen)
    assert len(t) and np.max(lost[t]/d[t]) <= .015
    stats['deferred'] += len(b)-len(t)
    stats['dropped'] += int(np.sum(lost[t] > 1.e-9))
    stats['loss'] = max(stats['loss'], np.max(lost[t]/d[t]))
    e = np.eye(len(s))[:, t]*scale[t]
    true = s@e
    keep_rows = k*keep
    u0 = (np.diag(keep_rows.sum(axis=1))-keep_rows.T)@e
    signs = m*allowed[:,None]*allowed
    u = (np.diag((k*signs).sum(axis=1))-(k*signs).T)@e
    # Direct evaluation of the two products in (7), for every column.
    implicit = (s@e)*signs[:,t] - e*estimate[:,None]
    stats['hash'] = max(stats['hash'], norm(implicit-u))
    assert np.allclose(u, implicit)
    stats['alias'] = max(stats['alias'], norm(u-u0))
    take = np.flatnonzero(h > 0)
    inv = np.zeros_like(h)
    inv[take] = 1./h[take]
    assert norm(np.sqrt(inv)[:,None]*(u-u0)) <= np.sqrt(11.)*gamma + 1.e-8
    q = np.zeros_like(s)
    for value in set(label[take]):
        idx = np.flatnonzero(label == value)
        q[np.ix_(idx,idx)] = np.eye(len(idx))-h[idx,None]/h[idx].sum()
    assert norm(q@u0-u0) < 1.e-8
    assert norm(q@q-q) < 1.e-8
    target = q@u
    ii, jj = np.nonzero(np.triu(inner, 1))
    incidence = (np.eye(len(s))[ii]-np.eye(len(s))[jj]).T
    w = inner[ii,jj]
    lap = np.diag(h)-inner
    # Infinite lazy sum as electrical flow, verified against the first steps.
    router = w[:,None]*(incidence.T@pinv(lap))
    flows = router@target
    assert norm(incidence@flows-target) < 1.e-7
    r = target.copy()
    prefix = np.zeros_like(flows)
    for _ in range(6):
        step = .5*w[:,None]*(incidence.T@(inv[:,None]*r))
        assert np.all(abs(step).sum(axis=0) <= .5*abs(r).sum(axis=0)+1.e-8)
        prefix += step
        r -= incidence@step
    assert norm(prefix+router@r-flows) < 1.e-7
    return t, a[ii], a[jj], w, flows, true, u0, target


def trial(name, f, split, rng, cutoff=.012):
    lap = f@f.T
    n = len(lap)
    white = sqrt_psd(pinv(lap))
    r = np.linalg.norm(white[:, :, None]-white[:,None,:],axis=0)
    chain = build(lap,r*r,rng,threshold=10.)[0]
    stats = dict(fallback=0,deferred=0,dropped=0,loss=0.,hash=0.,alias=0.)
    y = np.zeros((n, n-1))
    yp = y.copy()
    edges, weights, flow = [], [], []
    count = 0
    for active, nxt in zip(chain,chain[1:]):
        if active == nxt:
            continue
        a, _, _, s, _, _ = data(lap, r*r, active)
        u = np.flatnonzero(np.isin(a,sorted(active-nxt)))
        d = np.diag(s)
        scale = 1./np.sqrt(d)
        level = np.floor(np.log2(d))
        for j in sorted(set(level[u])):
            b = u[level[u]==j]
            while len(b):
                t, i0, i1, w, v, true, cut, target = batch(s,a,b,scale,split,rng,stats,cutoff)
                idx = np.arange(count,count+len(t))
                y[np.ix_(a,idx)] = true
                yp[np.ix_(a,idx)] = target
                assert norm(white[:,a]@(true-cut)) <= 2*np.sqrt(stats['loss'])+1.e-7
                edges.append((np.eye(n)[i0]-np.eye(n)[i1]).T)
                weights.append(w)
                block = np.zeros((len(w),n-1))
                block[:,idx] = v
                flow.append(block)
                b = np.setdiff1d(b,t)
                count += len(t)
    assert count == n-1
    inc = np.column_stack(edges)
    c = np.concatenate(weights)
    v = np.vstack(flow)
    assert norm(inc@v-yp) < 1.e-7
    nmat = np.eye(n-1)-np.linalg.pinv(y)@yp
    n2, n1 = norm(nmat), np.linalg.norm(nmat,1)
    assert max(n2,n1) < (1. if name == "weak_loose" else .125), (n2,n1)
    # Test every direction for energy and all terminal pairs for transport.
    u = v@np.linalg.solve(np.eye(n-1)-nmat,np.linalg.pinv(y))
    err = norm(inc@u-(np.eye(n)-np.ones((n,n))/n))
    assert err < 1.e-7
    energy = norm((u@f)/np.sqrt(c)[:,None])**2
    spectral = norm((white@inc)*np.sqrt(c))**2
    length = np.linalg.norm(white@inc,axis=0)
    pair = max(np.max(length@abs(u[:,i,None]-u[:,i+1:])/r[i,i+1:]) for i in range(n-1))
    assert spectral <= 2*len(flow)+1.e-6
    # Check the clipped potential on all pairs, including the worst sign
    # combination of the input edge differences for the l_infinity bound.
    assert norm(u@f) > 0
    probe = np.random.default_rng(941)
    phi = probe.normal(size=(n,10))
    raw = inc.T@phi
    ratios = abs(raw)/length[:,None]
    alpha = np.quantile(ratios,[.1,.5,.9],axis=0)
    max_lip, max_correction = 0.,0.
    for row in alpha:
        cut = np.clip(raw,-length[:,None]*row,length[:,None]*row)
        psi = u.T@cut
        cost = (c[:,None]*(raw-cut)**2).sum(axis=0)
        correction = ((f.T@(phi-psi))**2).sum(axis=0)
        assert np.all(correction <= energy*cost+1.e-8)
        max_correction = max(max_correction,np.max(correction/(cost+1.e-20)))
        for i in range(n-1):
            lip = abs(psi[i]-psi[i+1:])/(r[i,i+1:,None]*row)
            max_lip = max(max_lip,lip.max())
    assert max_lip <= pair+1.e-7
    print(f"{name:16} cutoff={cutoff:.4f} batches={len(flow):2} fallback={stats['fallback']:2} "
          f"deferred={stats['deferred']:2} dropped={stats['dropped']:2} loss={stats['loss']:.3g} "
          f"hash_err={stats['hash']:.2g} cross={stats['alias']:.2g}")
    print(f"  N2={n2:.5g} N1={n1:.5g} div_err={err:.2g} energy={energy:.4f} "
          f"spectral={spectral:.4f} transport={pair:.4f}")
    print(f'  clip_lip={max_lip:.4f} clip_correction={max_correction:.4f}')
    return stats


if __name__ == '__main__':
    rng = np.random.default_rng(8521)
    pts, edges, f = grid(4)
    split = np.array([u[0]>=2 for u in pts])
    across = np.array([u[0]==1 and v[0]==2 for u,v in edges])
    stats = [trial("unit_grid",f,split,rng)]
    keep = np.array([not flag or u[1:]==(0,0) for (u,v),flag in zip(edges,across)])
    stats.append(trial("single_bridge",f[:,keep],split,rng))
    from copy import deepcopy
    strict_rng = deepcopy(rng)
    stats.append(trial("weak_loose",f*np.where(across,.086,1.),split,rng))
    stats.append(trial("weak_strict",f*np.where(across,.086,1.),split,strict_rng,.003))
    path = np.diff(np.eye(36),axis=1)
    path[:,::2] *= 16
    stats.append(trial("heavy_return",path,np.arange(36)>=18,rng))
    for key in ('fallback','deferred','dropped','alias'):
        assert max(s[key] for s in stats)>1.e-8
