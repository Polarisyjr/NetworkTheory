"""Dense tests of the transfer and packing arguments. Not a fast constructor."""
import itertools
import math
import numpy as np

from curve_cross_transfer import grid, norm
from curve_resistance_basis import build, data
from curve_terminal_particles import pinv, sqrt_psd


def apsp(a):
    d = a.copy()
    np.fill_diagonal(d, 0.)
    for v in range(len(d)):
        np.minimum(d, d[:, v, None]+d[v], out=d)
    return d


def lap(c):
    return np.diag(c.sum(axis=1))-c


def labels(l, d, rng):
    seq, _, _ = build(l, d*d, rng, threshold=8.)
    stars, ext = [], []
    c = np.zeros_like(l)
    for active, nxt in zip(seq, seq[1:]):
        if active == nxt:
            continue
        ids, _, h, s, _, _ = data(l, d*d, active)
        piv = np.flatnonzero(np.isin(ids, sorted(active-nxt)))
        scale = 1/np.sqrt(np.diag(s)[piv])
        ext.append(h[:, piv]*scale)
        weights = np.maximum(-s, 0)
        c[np.ix_(ids, ids)] += weights
        stars.append((ids, weights, piv, scale))
    w = np.column_stack(ext)
    solve = np.linalg.solve(w.T@l@w, w.T)

    def route(b):
        x = solve@b
        offset = 0
        div = np.zeros_like(b)
        e, t, bound = 0., 0., 0.
        for ids, weights, piv, scale in stars:
            phi = np.zeros(len(ids))
            phi[piv] = x[offset:offset+len(piv)]*scale
            offset += len(piv)
            drop = phi[:, None]-phi
            f = weights*drop
            local = d[np.ix_(ids, ids)]
            e += .5*np.sum(f*drop)
            t += .5*np.sum(abs(f)*local)
            bound += np.sum(abs(phi)[:, None]*weights*local)
            div[ids] += f.sum(axis=1)
        assert norm(b-div) < 2.e-6
        assert t <= bound+1.e-6
        return e, t
    return c, route


def transfer(c, approx, d, rho, eps, rng):
    # Exact Euclidean scale proxy via all distances, and one gap in rho.
    # Directly verify the two sides of the bilinear inequality.
    src, dst = np.unravel_index(np.argmax(rho/(d+np.eye(len(d)))), d.shape)
    r = d[src, dst]
    s = .45*rho[src, dst]
    u = rho[src]
    mask = np.maximum(0., 1.-d[src]/(2*r))
    f = mask*np.clip(1.-u/s, 0., 1.)
    g = mask*np.clip((u-rho[src,dst]+s)/s, 0., 1.)
    assert f@c@g > -1.e-7 and not (f*g).any()
    assert np.all(rho[np.outer(f,g)>0] > .09*rho[src, dst])
    k = lap(c)
    assert abs(f@k@g+f@c@g) < 1.e-7
    assert abs(f@(approx-c)@g) <= eps*math.sqrt((f@k@f)*(g@k@g))+1.e-7
    for _ in range(30):
        side = rng.choice(2, size=len(d))
        f, g = side*rng.random(len(d)), (1-side)*rng.random(len(d))
        assert abs(f@(approx-c)@g) <= eps*math.sqrt((f@k@f)*(g@k@g))+1.e-7


def packing(d, rho, route, inv):
    # Select separated centres sharing a *single* destination.
    best = []
    for v in range(len(d)):
        chosen = []
        for u in np.argsort(-rho[:,v]):
            if rho[u,v] > 1.0 and all(rho[u,w] > .5 for w in chosen):
                chosen.append(u)
            if len(chosen) == 5:
                break
        if len(chosen) > len(best):
            best, dest = chosen, v
    assert len(best) > 1
    pairs = np.eye(len(d))[best]-np.eye(len(d))[dest]
    cones = np.maximum(.25-rho[best], 0.)
    values, energies = [], []
    for sig in itertools.product((-1,1), repeat=len(best)):
        b, g = sig@pairs, sig@cones
        assert np.all(abs(g[:,None]-g) <= rho+1.e-7)
        values.append(g@b)
        e, _ = route(b)
        assert abs(b@inv@b-e) < 2.e-6
        energies.append(e)
    assert abs(np.mean(values)-.25*len(best)) < 1.e-7
    assert abs(np.mean(energies)-sum(d[best,dest]**2)) < 2.e-6
    return len(best)


def compression(adj, d):
    # Compress every shortest path tree separately. Each tree is a possible
    # single cluster. Check every chain interval, then the concatenated route.
    rho = apsp(adj)
    n = len(adj)
    assert np.all(np.isfinite(rho))
    worst = 0
    for src in range(n):
        par = {v: int(np.argmin(adj[v]+rho[src])) for v in range(n) if v != src}
        sizes = np.ones(n, int)
        heavy = {}
        for v in np.argsort(-rho[src]):
            if v == src:
                continue
            p = par[v]
            assert abs(rho[src,v]-adj[v,p]-rho[src,p]) < 1.e-7
            sizes[p] += sizes[v]
            if p not in heavy or sizes[heavy[p]] < sizes[v]:
                heavy[p] = v
        hop, total = np.zeros(n, int), np.zeros(n)
        for v in np.argsort(rho[src]):
            if v != src and heavy.get(par[v]) == v:
                continue
            if v != src:
                hop[v], total[v] = hop[par[v]]+1, total[par[v]]+adj[v,par[v]]
            chain = [v]
            while chain[-1] in heavy:
                chain.append(heavy[chain[-1]])
            for j in range(1, len(chain)):
                w, a = chain[j], chain[j-(j & -j)]
                length = rho[src,w]-rho[src,a]
                assert length >= d[w,a]-1.e-7
                hop[w], total[w] = hop[a]+1, total[a]+length
        assert max(abs(total-rho[src])) < 1.e-7
        worst = max(worst, max(hop))
    return worst


def trial(label, f, rng):
    n = len(f)
    l = f@f.T
    inv = pinv(l)
    d2 = np.diag(inv)[:,None]+np.diag(inv)-2*inv
    np.fill_diagonal(d2, 0.)
    d = np.sqrt(d2)
    c, route = labels(l, d, rng)
    eps = .06
    z = rng.uniform(-eps/2, eps/2, c.shape)
    approx = c*(1+.5*(z+z.T))
    # Remove weak edges and insert a chord. Charge the absolute trace in
    # the base energy metric, so that even this support change respects eps.
    mass = np.triu(c*d2, 1)
    weak = np.flatnonzero(mass > 1.e-12)
    budget = eps/4
    count = 0
    for idx in weak[np.argsort(mass.ravel()[weak])]:
        u,v = divmod(int(idx), n)
        if approx[u,v]*d2[u,v] > budget:
            break
        budget -= approx[u,v]*d2[u,v]
        approx[u,v] = approx[v,u] = 0.
        count += 1
    u,v = np.unravel_index(np.argmax(d2), d2.shape)
    approx[u,v] += eps/(4*d2[u,v])
    approx[v,u] = approx[u,v]
    assert norm(sqrt_psd(pinv(lap(c)))@lap(approx-c)@sqrt_psd(pinv(lap(c)))) < eps+1.e-7
    paths = np.full((n, n), np.inf)
    prob = np.triu(approx*d2, 1).ravel()
    for i in rng.choice(n*n, size=n, p=prob/prob.sum()):
        a, b = divmod(int(i), n)
        paths[a,b] = paths[b,a] = d[a,b]
    # Small sampling budget deliberately leaves disconnected vertices.
    rho = apsp(np.minimum(paths, 8*d))
    transfer(c, approx, d, rho, eps, rng)
    q = packing(d, rho, route, inv)
    bad = rho > 2.5*d
    miss = .5*np.sum(c*d2*bad)
    assert miss <= .5*np.sum(approx*d2*bad)/(1-eps/2)+eps/4+1.e-7
    assert np.all(rho >= d-1.e-6)
    # Exercise the terminal replacement with exact parent distances and a
    # complete child. This is not the asymptotic shrinking algorithm.
    selected = set()
    covers = {}
    for j in range(math.floor(math.log2(d[d>0].min())), math.ceil(math.log2(d.max()))+1):
        r = 2.**j
        cand = np.flatnonzero(np.any((d <= r) & (rho > 1.5*r), axis=1))
        centres = []
        for v in cand:
            if all(rho[v,w] > .74*r for w in centres):
                centres.append(v)
        selected.update(centres)
        for v in cand:
            a = min(centres, key=lambda w:rho[v,w])
            assert rho[v,a] <= .74*r+1.e-7
            covers[j,v] = a
    child = sorted(selected)
    a = np.ix_(child,child)
    paths[a] = np.minimum(paths[a], d[a])
    np.fill_diagonal(paths, np.inf)
    full = apsp(paths)
    assert np.all(full <= 8*d+1.e-7)
    assert np.allclose(full, apsp(np.minimum(paths,8*d)))
    hops = compression(paths, d)
    print(f"{label:17} n={n} deleted={count} shared={q} missed_mass={miss:.3f} "
          f"child={len(selected)} stretch={np.max(full/(d+np.eye(n))):.3f} hops={hops}")


if __name__ == "__main__":
    rng = np.random.default_rng(33019)
    points, edges, f = grid(4)
    trial("grid", f, rng)
    ix = [i for i,(u,v) in enumerate(edges)
          if not (u[0]==1 and v[0]==2 and u[1:] != (0,0))]
    trial("bridge_grid", f[:,ix], rng)
    trial("weighted_grid", f[:,ix]*2.**rng.uniform(-2,2,len(ix)), rng)
    trial("path", np.diff(np.eye(50),axis=1), rng)
    # A path with dyadic shortcuts has some two-edge proposals involving a
    # shorter virtual edge. Check the increasing-distance replacement rule.
    n = 33
    d = np.sqrt(abs(np.subtract.outer(np.arange(n), np.arange(n))))
    true = np.where(d == 1, 1., np.inf)
    for j in range(1,6):
        for i in range(0,n-1,2**j):
            a = i+2**j
            true[i,a] = true[a,i] = d[i,a]
    shortest = apsp(true)
    assert np.all(shortest <= 4*d+1.e-6)
    count = 0
    for a,b in sorted(itertools.combinations(range(n),2), key=lambda e:d[e]):
        if b-a < 16:
            continue
        assert 8*d[a,a+1]+shortest[a+1,b] <= 4*d[a,b]
        assert shortest[a,a+1] < 8*d[a,a+1]
        count += 1
    print(f"dyadic path virtual replacements={count} compressed hops={compression(true,d)}")
