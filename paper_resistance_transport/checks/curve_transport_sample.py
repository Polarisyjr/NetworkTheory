"""Small dense tests of weighted margins and exact sampling moments."""
import numpy as np

from curve_cross_transfer import grid, norm
from curve_resistance_basis import build, data
from curve_terminal_particles import pinv, sqrt_psd


def reduce_table(table, lap, rng):
    # Try 2x2 margin-preserving pivots. Test the needed conclusion directly.
    n = len(lap)
    ident = np.eye(n)
    a, b = np.nonzero(table)
    if len(a) == 0:
        return table.copy()
    edge = (ident[a]-ident[b]).T
    original = (edge*table[a, b])@edge.T
    inv = sqrt_psd(pinv(original))
    proj = original@pinv(original)
    result = table.copy()
    error = np.zeros_like(lap)
    for i, j in rng.permutation(np.column_stack((a, b))):
        if result[i, j] == 0:
            continue
        x, y = np.nonzero(result)
        valid = np.flatnonzero((x != i) & (y != j))
        if not len(valid):
            break
        for k in rng.permutation(valid)[:4]:
            u, v = x[k], y[k]
            if np.linalg.norm((ident-proj)[:,i]-(ident-proj)[:,u]) > 1.e-6:
                continue
            r = min(result[i, j], result[u, v])
            h, g = inv[:, i]-inv[:, u], inv[:, j]-inv[:, v]
            delta = r*(np.outer(h, g)+np.outer(g, h))
            if np.linalg.norm(error+delta, 'fro') > .55:
                continue
            result[i,j] -= r
            result[u,v] -= r
            result[i,v] += r
            result[u,j] += r
            error += delta
            break
    for axis in [0, 1]:
        assert np.allclose(result.sum(axis), table.sum(axis))
    i, j = np.nonzero(result)
    z = (ident[i]-ident[j]).T
    actual = (z*result[i,j])@z.T
    assert np.linalg.eigvalsh(1.56*original-actual).min() > -1.e-8
    assert np.linalg.eigvalsh(actual-.44*original).min() > -1.e-8
    return result


def trial(name, incidence, rng):
    lap = incidence@incidence.T
    n = len(lap)
    inv = pinv(lap)
    white = sqrt_psd(inv)
    d = np.diag(inv)
    dist2 = np.maximum(d[:, None]+d-2*inv, 0)
    chain = build(lap, dist2, rng, threshold=8.)[0]
    records, w = [], []
    for active, nxt in zip(chain, chain[1:]):
        if active == nxt:
            continue
        a, _, h, s, _, lev = data(lap, dist2, active)
        u = np.flatnonzero(np.isin(a, sorted(active-nxt)))
        scale = 1/np.sqrt(np.diag(s)[u])
        w.append(h[:,u]*scale)
        records.append((a, u, s, scale, lev[a[u]]))
    w = np.column_stack(w)
    # A dense, signed coefficient vector with repeated bins.
    x = rng.choice([-1.,1.], n-1)*rng.uniform(1.,1.85,n-1)
    demand = lap@w@x
    i0 = multi = changed = groups = 0
    mass, volts, arcs = [], [], []
    unweighted = np.zeros(n)
    for a, u, s, scale, lev in records:
        vals = x[i0:i0+len(u)]*scale
        i0 += len(u)
        c = np.maximum(-s, 0.)
        # Restore true self-return mass.
        np.fill_diagonal(c, np.maximum(0., np.diag(lap)[a]-np.diag(s)))
        labels = np.floor(np.log2(abs(vals))).astype(int)
        degrees = np.floor(np.log2(np.diag(s)[u])).astype(int)
        for sign, level, degree in sorted(set(zip(np.sign(vals), labels, degrees))):
            select = (np.sign(vals)==sign) & (labels==level) & (degrees==degree)
            height = sign*2.**level
            idx = u[select]
            weight = vals[select]/height
            y = np.zeros_like(c)
            y[idx] = weight[:,None]*c[idx]
            reduced = reduce_table(y, s, rng)
            groups += 1
            multi += int(len(idx)>1)
            changed += int(np.max(abs(reduced-y)) > 1.e-10)
            # Control: preserving margins before applying nonconstant voltages.
            bare = np.zeros_like(c)
            bare[idx] = c[idx]
            diff = reduce_table(bare, s, rng)-bare
            unweighted[a] -= diff[idx].T@vals[select]
            np.fill_diagonal(reduced,0.)
            assert (reduced*dist2[np.ix_(a,a)]).sum() <= 3.13*lev[select].sum()+1.e-7
            assert reduced.sum() <= 3.13*np.diag(s)[idx].sum()+1.e-7
            charge = (reduced*np.sqrt(dist2[np.ix_(a,a)])).sum()*abs(height)
            assert charge <= 3.13*np.sqrt(2*lev[select].max())*abs(x[i0-len(u):i0][select]).sum()+1.e-7
            i, j = np.nonzero(reduced)
            mass.extend(reduced[i, j])
            volts.extend([height]*len(i))
            arcs.extend(zip(a[i], a[j]))
    i, j = np.array(arcs).T
    c = np.array(mass)
    flow = c*np.array(volts)
    edges = (np.eye(n)[i]-np.eye(n)[j]).T
    delta = norm(edges@flow-demand)
    assert delta < 1.e-7
    z = white@edges
    energy = (flow**2/c).sum()
    cost = abs(flow)@np.sqrt(dist2[i,j])
    spectral = norm((z*c)@z.T)
    assert spectral <= 6.25*(len(chain)-1)+1.e-7
    assert energy <= 3.13*(x@x)+1.e-7
    prob = .5*((flow**2/c)/energy+abs(flow)*np.sqrt(dist2[i,j])/cost)
    assert abs(prob.sum()-1) < 1.e-8
    mean = z@flow
    second = (z*(flow**2/prob))@z.T
    cov = second-np.outer(mean,mean)
    assert norm(second) <= 2*energy*spectral+1.e-7
    assert np.trace(second) <= 2*cost**2+1.e-7
    assert np.linalg.eigvalsh(cov).min() > -1.e-6
    assert np.max(abs(flow)*np.sqrt(dist2[i,j])/prob) <= 2*cost+1.e-7
    print(f"{name:16} groups={groups:2} multi={multi:2} moved={changed:2} div_err={delta:.2e} "
          f"bare_err={norm(unweighted):.2e} op_ratio={norm(second)/(2*energy*spectral):.5f} "
          f"trace_ratio={np.trace(second)/(2*cost**2):.5f}")
    return norm(unweighted)


if __name__ == '__main__':
    rng = np.random.default_rng(6024)
    pts, edges, f = grid(4)
    keep = [j for j,(u,v) in enumerate(edges) if not(u[0]==1 and v[0]==2 and u[1:]!=(0,0))]
    control = trial("unit_grid", f, rng)
    control += trial("single_bridge", f[:,keep], rng)
    control += trial("weighted_bridge", f[:,keep]*2.**rng.uniform(-2,2,len(keep)), rng)
    path = np.diff(np.eye(36),axis=1)
    path[:,::2] *= 16
    trial("heavy_return",path,rng)
    assert control > 1.e-4
