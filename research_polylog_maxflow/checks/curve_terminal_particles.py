"""Dense checks for the terminal routing circuit and the lifted rewire solver."""
import numpy as np

from curve_cross_transfer import grid, inverse, norm


def pinv(lap):
    return np.linalg.pinv(lap, rcond=1e-11, hermitian=True)


def sqrt_psd(mat):
    d, w = np.linalg.eigh(mat)
    return (w * np.sqrt(np.where(d > 1.e-10, d, 0))) @ w.T


def schur(lap, active):
    gone = np.setdiff1d(np.arange(len(lap)), active)
    block = lap[np.ix_(active, gone)]
    return lap[np.ix_(active, active)] - block @ pinv(lap[np.ix_(gone, gone)]) @ block.T


def layers(f, rng):
    """Exact Schur, then small perturbations. No fast sparsification here."""
    a = np.arange(len(f))
    ans = []
    while len(a) > 1:
        lap = schur(f @ f.T, a)
        r, s = np.where(np.triu(lap, 1) < -1e-12)
        c = -lap[r, s] * rng.uniform(.9999, 1.0001, len(r))
        inc = (np.eye(len(a))[r] - np.eye(len(a))[s]).T
        mat = inc * np.sqrt(c)
        d = np.diag(mat @ mat.T)
        adj = np.diag(d)-mat @ mat.T
        for _ in range(100):
            u = rng.random(len(a)) < .38
            u = u & (adj@u <= d/2)
            if np.any(u):
                break
        assert u.any() and not u.all()
        ans.append((a, u, inc, mat, c))
        a = a[~u]
    return ans


def circuit(f, chain, terms, q, rng):
    n, t = len(f), len(terms)
    basis = sqrt_psd(schur(f@f.T, terms))
    dmax = np.diag(f @ f.T).max()
    base = np.eye(n)[:, terms]
    counts = base.sum(axis=1).astype(int)*q
    maps = base.copy()
    allcols, sends = [], []
    merged = 0
    steps = 0
    for a, u, inc, mat, c in chain:
        probs = abs(inc)*c
        d = probs.sum(axis=1)
        probs /= d[:, None]
        flow = np.zeros((len(c), t))
        drift = flow.copy()
        initial = maps[a[u]]
        for _ in range(100):
            start = np.where(u & (counts[a] > 0))[0]
            if not len(start):
                break
            steps += 1
            old = maps.copy()
            ns = counts.copy()
            z = old@basis
            ix = ns > 0
            assert np.allclose(old.sum(axis=0), 1)
            assert np.allclose(old.sum(axis=1)*q, ns)
            assert norm((z[ix].T*(q/ns[ix]))@z[ix]) <= 2*dmax+1e-9
            merged += sum(np.sum(old[a[v]] > 1e-14) > 1 for v in start)
            maps[a[start]], counts[a[start]] = 0, 0
            before = flow.copy()
            expect = mat[start].T @ (old[a[start]] / d[start, None])
            drift += expect
            left = np.zeros((len(c), len(c)))
            right = np.zeros((t, t))
            for v in start:
                k = ns[a[v]]
                e = np.flatnonzero(probs[v])
                law = probs[v, e]
                # Conditional centered second moments, computed exactly.
                unit = np.eye(len(c))[:, e] * (inc[v, e]/np.sqrt(c[e]))
                centered = unit - (unit@law)[:, None]
                cov = (centered*law)@centered.T
                zv = z[a[v]]
                left += cov*(zv@zv)/k
                right += np.trace(cov)*np.outer(zv, zv)/k
                occ = rng.multinomial(k, law)
                for edge, num in zip(e, occ):
                    if num:
                        dest = a[np.where(inc[:, edge] == -inc[v, edge])[0][0]]
                        moved = old[a[v]]*(num/k)
                        maps[dest] += moved
                        counts[dest] += num
                        flow[edge] += moved * inc[v, edge] / np.sqrt(c[edge])
            assert norm(left) <= 4*dmax/(min(c)*q) + 1e-9
            assert norm(right) <= 2*dmax/(min(c)*q) + 1e-9
            assert np.isfinite((flow-before-expect)@basis).all()
        assert not counts[a[u]].any()
        ideal = np.linalg.pinv(mat[u]) @ initial
        assert norm(mat[u] @ flow-initial) < 1e-10
        assert norm((np.eye(len(c))-mat[u].T@np.linalg.pinv(mat[u].T))@drift) < 1e-10
        assert norm((flow-ideal)@basis) <= norm((flow-drift)@basis)+1e-10
        mask = np.any(abs(flow)>1e-14, axis=1)
        allcols.append(np.eye(n)[:, a] @ mat[:, mask])
        sends.append(flow[mask])
    h, y = np.column_stack(allcols), np.vstack(sends)
    pi = np.eye(t)-np.ones((t, t))/t
    assert norm((h@y-base)@pi) < 1e-9
    err = norm((y@basis).T@(y@basis)-pi)
    assert merged > 0
    return h, y, err, steps, merged


def query(f, chain, rng):
    points, _, _ = grid(4)
    a = np.zeros(f.shape[1])
    a[[0, 3, 11]] = rng.normal(size=3)
    s = [5, 16, 27, 29]
    idx = [0, 2, 12, 26, 32, 50, 61, 63]
    used = np.any(f[:, s] != 0, axis=1) | np.any(f[:, a != 0] != 0, axis=1)
    used[idx] = True
    terms = np.flatnonzero(used)
    t = len(terms)
    pi = np.eye(t)-np.ones((t, t))/t
    for q in (2, 32, 512, 8192):
        h, y, err, steps, merged = circuit(f, chain, terms, q, rng)
        print("t=%d Q=%d steps=%d mixed_sends=%d edges=%d gram_error=%.6g" %
              (t, q, steps, merged, h.shape[1], err))
    assert err < .04
    inv = pi@y.T@y@pi
    jh = h.T@inverse(h)@h
    op = h[terms].T@inv@h[terms] + np.eye(h.shape[1])-jh
    raw = np.eye(len(points))[:, idx[::2]] - np.eye(len(points))[:, idx[1::2]]
    for factor in (1e-4, 1., 1e4):
        e = factor*raw
        small = np.column_stack((h, e))
        aug = np.column_stack((f, e))
        ai = np.linalg.pinv(small, rcond=1e-12)
        proj = np.eye(small.shape[1])-ai@small
        delta = np.eye(small.shape[1])
        delta[:-4, :-4] = op
        bounds = np.linalg.eigvalsh(proj@delta@proj)
        assert bounds[-1] < 4*len(chain)
        assert min(bounds[bounds > .01]) > .999
        errors = []
        for mode in ("proj", "point"):
            if mode == "proj":
                coeff = np.r_[a, rng.normal(size=4)]
                b = aug@coeff
                budget = norm(coeff)
            else:
                b = raw@rng.normal(size=4)
            flow = np.linalg.lstsq(aug, b, rcond=1e-12)[0]
            if mode == "point":
                budget = norm(flow)
            init = ai@b
            x = np.zeros_like(init)
            for _ in range(110*len(chain)):
                x = proj @ (x-delta@(init+proj@x)/(4*len(chain)))
            sol = init+x
            phi = inv@(h[terms]@sol[:-4])
            read = np.r_[f[terms][:, s].T@phi, sol[-4:]]
            correct = np.r_[flow[s], flow[-4:]]
            errors.append(norm(read-correct)/budget)
        assert max(errors) < .05
        print("added_conductance=%g proj_error=%.6g point_error=%.6g" %
              (factor**2, *errors))


def contrast():
    # Leaves of a binary tree arrive at its root deterministically.
    # Restrict to demands antisymmetric within each pair of siblings.
    # Then independent walkers choose one of two new leaves after the root.
    rng = np.random.default_rng(730)
    q = 16
    for t in (16, 64, 256, 1024):
        fractions = rng.binomial(q, .5, (1200, t))/q
        gap = fractions[:, ::2]-fractions[:, 1::2]
        excess = np.sum(gap**2, axis=1)
        theory = t/(4*q)
        assert abs(excess.mean()/theory-1) < .05
        # Mixed walkers all carry the same zero net demand on this subspace.
        mixed = np.repeat(fractions.mean(axis=1, keepdims=True), t, axis=1)
        assert np.all(mixed[:, ::2] == mixed[:, 1::2])
        print("leaves=%d Q=%d unmixed_mean=%.5g theory=%.5g mixed=0" %
              (t, q, excess.mean(), theory))


def main():
    rng = np.random.default_rng(43015)
    points, edges, f = grid(4)
    cut = [i for i, (a, b) in enumerate(edges) if a[0] == 1 and b[0] == 2]
    f = np.delete(f, cut[1:], axis=1)
    chain = layers(f, rng)
    print("two half boxes, one bridge, layers=%d" % len(chain))
    query(f, chain, rng)
    contrast()
    for side in (2, 4, 6):
        _, _, box = grid(side)
        g = inverse(box)
        diameter = np.max(np.diag(g)[:, None]+np.diag(g)[None, :]-2*g)
        print("side=%d box_R=%.6g spanning_path_R=%d" % (side, diameter, side**3-1))


if __name__ == "__main__":
    main()
