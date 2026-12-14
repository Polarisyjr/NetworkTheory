"""Small exact-metric tests. No implementation of near-linear preprocessing."""
import numpy as np

from curve_cross_transfer import grid, norm
from curve_resistance_paths import pinv, sqrt_psd


def distances(z):
    return np.linalg.norm(z[:,None]-z[None,:], axis=2)


def route(d, z, rng, D=.45):
    n = len(d)
    dz = distances(z)
    assert np.all(dz <= d+1.e-7)
    prices = 2.**np.arange(-int(np.ceil(np.log2(n))),1)
    e, f = np.triu_indices(n,1)
    scales = np.ceil(np.log2(d[e,f])).astype(int)
    weights = np.zeros((n,n))
    steps = len(prices)
    counts = np.zeros((steps,4))
    hop_max = 0
    stretch = loss = 0.
    for exponent in sorted(set(scales)):
        radius = 2.**exponent
        pairs = np.column_stack((e[scales==exponent],f[scales==exponent]))
        # In this diagnostic all pairs of an original distance band are used.
        alive = np.ones(len(pairs),dtype=bool)
        previous = np.arange(n)
        prefix = [[i] for i in range(n)]
        lengths = np.zeros(n)
        for j,t in enumerate(prices):
            rho = np.maximum(d, dz/np.sqrt(t))
            bad = rho[pairs[:,0],pairs[:,1]] > 4*D*radius
            assert not np.any(bad & ~alive)
            active = np.unique(pairs[bad])
            p = np.full(n,-1)
            reps = []
            witnesses = []
            for v in rng.permutation(active):
                if p[v] != -1:
                    continue
                reps.append(v)
                p[active[(p[active]<0) & (rho[v,active] <= 2*D*radius)]] = v
                u,w = pairs[np.flatnonzero(bad & ((pairs==v).any(axis=1)))[0]]
                witnesses.append(w if v==u else u)
            if reps:
                q = len(reps)
                assert np.all(rho[active,p[active]] <= 2*D*radius)
                balls = np.maximum(D*radius-rho[reps],0)
                assert np.all((balls>0).sum(axis=0)<=1)
                # Maximum over all 2^q sign choices on each point pair.
                diff = abs(balls[:,:,None]-balls[:,None,:]).sum(axis=0)
                assert np.all(diff <= rho+1.e-8)
                assert abs(balls[np.arange(q),reps].sum() -
                           balls[np.arange(q),witnesses].sum() - q*D*radius)<1.e-8
            pool = np.union1d(previous[previous>=0],np.array(reps,dtype=int))
            demand = [(previous[v],p[v]) for v in active]
            solved = pairs[alive & ~bad]
            demand.extend((previous[u],previous[v]) for u,v in solved)
            cap = 8*D*radius
            assert all(rho[u,v]<=cap+1.e-8 for u,v in demand)
            # Greedy radius-cap net. Every demand goes through the center
            # covering its first endpoint, with both legs at most 2*cap.
            center = np.full(n,-1)
            edge = {}
            for v in rng.permutation(pool):
                if center[v] == -1:
                    assigned = pool[(center[pool]<0) & (rho[v,pool]<=cap)]
                    center[assigned] = v
            def connect(u,v):
                if u==v:
                    return []
                out = []
                for x,y in [(u,center[u]),(center[u],v)]:
                    if x==y:
                        continue
                    assert x>=0 and y>=0 and rho[x,y] <= 2*cap+1.e-8
                    key = tuple(sorted((x,y)))
                    edge[key] = 2*cap
                    out.append(y)
                return out
            for u,v in solved:
                middle = connect(previous[u],previous[v])
                path = prefix[u]+middle+prefix[v][-2::-1]
                assert path[0]==u and path[-1]==v
                total = lengths[u]+lengths[v]+len(middle)*2*cap
                assert total <= (j*4+2)*2*cap+1.e-7
                stretch = max(stretch,total/d[u,v])
                hop_max = max(hop_max,len(path)-1)
            for v in active:
                link = connect(previous[v],p[v])
                prefix[v].extend(link)
                assert prefix[v][-1] == p[v]
                lengths[v] += len(link)*2*cap
            for (u,v),length in edge.items():
                assert length >= d[u,v]-1.e-7
                cost = (dz[u,v]/length)**2
                assert cost <= t+1.e-8
                loss += cost
                weights[u,v] += 1./length**2
            counts[j] += (len(active),len(reps),len(edge),len(solved))
            previous, alive = p, bad
            if not np.any(alive):
                break
        assert not np.any(alive)
    assert counts[:,3].sum() == n*(n-1)//2
    weights += weights.T
    lap = np.diag(weights.sum(axis=1))-weights
    assert abs(np.trace(z.T@lap@z)-loss)<1.e-7
    return lap, counts, prices, hop_max, stretch, loss


def test(name, f, rng):
    lap = f@f.T
    white = sqrt_psd(pinv(lap))
    d = distances(white)
    n = len(d)
    probes = np.column_stack((rng.normal(size=(n,3)),np.eye(n)[:,[0,n//2,-1]]))
    probes[:,0] = np.where(np.arange(n)<n//2,0.,1.)
    phi = white@probes
    phi /= np.linalg.norm(f.T@phi,axis=0)
    w = np.ones(phi.shape[1])
    checks = []
    for j in range(8):
        z = phi*np.sqrt(w/w.sum())
        h, nums, ts, hops, stretch, price = route(d,z,rng)
        cost = np.diag(phi.T@h@phi)
        assert abs(cost@w/w.sum()-price)<1.e-7
        if j==0:
            print(f"{name:16} hops={hops:2} stretch={stretch:.2f} price={price:.5f} "
                  f"worst_spectral={norm(white@h@white):.5f}")
            for t,(active,q,edges,done) in zip(ts,nums):
                if edges:
                    print(f"  t={t:.6f} active={active:4.0f} reps={q:4.0f} "
                          f"t*reps={t*q:6.2f} edges={edges:4.0f} solved={done:4.0f}")
        checks.append(cost)
        w *= 1+cost
    print(f"  8-round mean test max={np.max(np.mean(checks,axis=0)):.6f}")


if __name__ == '__main__':
    rng = np.random.default_rng(77310)
    pts, edges, f = grid(4)
    keep = [j for j,(u,v) in enumerate(edges) if not(u[0]==1 and v[0]==2 and u[1:]!=(0,0))]
    test("unit_grid",f,rng)
    test("single_bridge",f[:,keep],rng)
    test("weighted_bridge",f[:,keep]*2.**rng.uniform(-2,2,len(keep)),rng)
    path = np.diff(np.eye(48),axis=1)
    path[:,::2] *= 16
    test("heavy_return",path,rng)
