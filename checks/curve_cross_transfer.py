"""Dense diagnostics for cross projections and energy accounting. Requires NumPy."""
import math
from itertools import product

import numpy as np


def norm(matrix):
    return np.linalg.norm(matrix, 2)


def inverse(f):
    return np.linalg.pinv(f @ f.T, rcond=1e-12, hermitian=True)


def transfer(g, f, a, d):
    n = g.shape[1]
    x, k = np.zeros((n, f.shape[1])), np.zeros((f.shape[1], f.shape[1]))
    amplification = 0.
    weights = []
    for j in range(1, d + 1):
        alpha = (-1)**(j - 1) * 2 * math.comb(2*d, d-j) / math.comb(2*d, d)
        weights.append(alpha)
        t = j / (2*a*d)
        h = np.column_stack((g, t*f))
        proj = h.T @ inverse(h) @ h
        x += (alpha/t) * proj[:n, n:]
        k += (alpha/t**2) * proj[n:, n:]
        amplification += abs(alpha)/t**2
    assert amplification <= 2*d*(2*a*d)**2
    for l in range(d):
        assert abs(sum(w*(j/d)**(2*l) for j, w in enumerate(weights, 1))
                   - float(l == 0)) < 1e-12
    return x, k, amplification


def grid(side):
    points = list(product(range(side), repeat=3))
    ids = {v: i for i, v in enumerate(points)}
    edges = []
    for v in points:
        for axis in range(3):
            w = list(v)
            w[axis] += 1
            if tuple(w) in ids:
                edges.append((v, tuple(w)))
    f = np.zeros((len(points), len(edges)))
    for e, (v, w) in enumerate(edges):
        f[ids[v], e], f[ids[w], e] = 1, -1
    return points, edges, f


def example():
    rng = np.random.default_rng(7561)
    points, edges, f = grid(4)
    removed = {}
    for i, j, z in product((0, 2), (0, 2), range(4)):
        a, b = (i, j, z), (i+1, j, z)
        c, d = (i, j+1, z), (i+1, j+1, z)
        removed[edges.index((a, b))] = [(edges.index((a, c)), 1),
                                       (edges.index((c, d)), 1),
                                       (edges.index((b, d)), -1)]
    keep = [e for e in range(len(edges)) if e not in removed]
    scale = rng.uniform(.78, 1.38, len(keep))
    v = np.eye(len(edges))[keep] * scale[:, None]
    u = v.T / scale**2
    for e, path in removed.items():
        for i, sign in path:
            u[e] += sign*u[i]
    g = f @ v.T
    assert norm(u @ g.T - f.T) < 1e-12
    assert norm(v @ f.T - g.T) < 1e-12
    lg, lh = inverse(g), inverse(f)
    x, k = g.T @ lg @ f, f.T @ lg @ f
    jg, jh = g.T @ lg @ g, f.T @ lh @ f
    d = g.T @ lh @ f
    kap = max(1., norm(k), norm(d)**2)
    a = 2**math.ceil(math.log2(math.sqrt(kap)))
    assert norm(d.T @ x - jh) < 1e-11
    assert norm(d @ k @ d.T - jg) < 1e-11
    print("grid n=%d reference=%d target=%d kappa=%.5f" %
          (len(points), f.shape[1], g.shape[1], kap))
    for r in (1, 2, 4, 8):
        x0, k0, amp = transfer(g, f, a, r)
        err = max(norm(x0-x), norm(k0-k))
        assert err < 2*r*kap*4**(-r) + 1e-10
        print("nodes=%d amplification=%.2f max_error=%.3g" % (r, amp, err))

    # Deliberately introduce leakage into the cycle space.
    noise = rng.normal(size=k.shape)
    noise = noise + noise.T
    k0 = k0 + noise * (.2/kap/norm(noise))
    residual = np.eye(len(keep)) - d @ k0 @ d.T
    qg, qh = np.eye(len(keep))-jg, np.eye(len(edges))-jh
    mx = np.zeros_like(x)
    leak = np.zeros_like(x)
    for i in range(1, 13):
        mx = residual @ mx + d @ k0 @ jh
        leak = residual @ leak + d @ k0
        mj = np.eye(len(keep)) - np.linalg.matrix_power(residual, i)
        assert norm(mx-mj@x) < 1e-11
        assert norm(mj-jg) <= .201**i + 1e-11
        if i in (1, 4, 8, 12):
            print("steps=%d error_J=%.3g error_X=%.3g unfiltered_leak=%.3g" %
                  (i, norm(mj-jg), norm(mx-x), norm(leak@qh)))
    assert norm(leak @ qh) > .001
    # Use a dense orthogonal change of basis to isolate the identities.
    w = np.linalg.qr(rng.normal(size=k.shape))[0]
    z = w.T @ f.T @ lh
    assert norm(w @ (z @ g) - d.T) < 1e-11
    y0 = rng.normal(size=len(keep))
    for size in (0., 1e3, 1e6):
        y = y0 + size*(qg @ rng.normal(size=len(keep)))
        c = z @ (g @ y)
        signal = jg @ y
        assert norm(c) <= math.sqrt(kap)*norm(signal) + 1e-7
        assert norm(mx @ w @ c - signal) < 1e-6
        t = y0 + size*(g.T @ rng.normal(size=len(points)))
        b = t - v @ (u @ t)
        coeff = w.T @ (u @ t) - z @ (f @ (u @ t))
        target = qg @ t
        assert norm(b) + norm(coeff) <= (1 + norm(v)*norm(u) + norm(u))*norm(target) + 1e-7
        assert norm((np.eye(len(keep))-mj) @ (b + v @ (w @ coeff))-target) < 1e-6
        print("nuisance=%.0e grad_coeff/grad=%.4f cycle_coeff/cycle=%.4f" %
              (size, norm(c)/norm(signal), np.hypot(norm(b),norm(coeff))/norm(target)))

    # Coordinate updates and squared-coefficient input sampling, exact moments.
    c = np.zeros(len(edges))
    b = np.zeros(len(points))
    for _ in range(100):
        i = rng.integers(len(points))
        delta = rng.normal()
        b[i] += delta
        c += z[:, i]*delta
        b[0] -= delta
        c -= z[:, 0]*delta
        assert norm(c-z@b) < 1e-11
    m = mx @ w
    weights = c**2 / (c @ c)
    out = m * ((c @ c)/c)
    assert norm(out @ weights - g.T @ lg @ b) < 1e-8
    assert np.max(out**2 @ weights) <= (c @ c)*norm(m)**2 + 1e-10
    print("online=100 squared-input moments checked")
    # A disconnected reference is valid for the one-sided claim.
    f0 = f[:, :9]
    x0, k0, _ = transfer(g, f0, a, 8)
    assert norm(x0-g.T@lg@f0) + norm(k0-f0.T@lg@f0) < 1e-9
    print("disconnected reference: one-sided transfer checked")


def cut():
    for side in (2, 4, 6):
        points, edges, f = grid(side)
        test = np.array([int(v[0] < side//2) for v in points])
        across = np.flatnonzero(test @ f)
        g = np.delete(f, across[1:], axis=1)
        ratio = norm(test @ f)**2 / norm(test @ g)**2
        assert ratio == side**2
        print("side=%d face cut ratio=%d" % (side, ratio))




def rewire():
    """Two disconnected boxes, many scales of reconnection, two types of RHS."""
    rng = np.random.default_rng(2807)
    points, edges, f = grid(4)
    cut_edges = [i for i, (s, t) in enumerate(edges) if s[0] == 1 and t[0] == 2]
    g = np.delete(f, cut_edges, axis=1)
    terminals = np.array([i for i, v in enumerate(points) if v[0] in (1, 2)])
    inner = np.setdiff1d(np.arange(len(points)), terminals)
    lap = g @ g.T
    block = lap[np.ix_(terminals, inner)]
    schur = lap[np.ix_(terminals, terminals)] - block @ np.linalg.solve(
        lap[np.ix_(inner, inner)], block.T)
    h = []
    for i, s in enumerate(terminals):
        for j in range(i):
            if schur[i, j] < -1e-12:
                h.append((np.eye(len(points))[s]-np.eye(len(points))[terminals[j]])
                         * np.sqrt(-schur[i, j] * rng.uniform(.5, 2.)))
    h = np.array(h).T
    jh = h.T @ inverse(h) @ h
    jg = g.T @ inverse(g) @ g
    x = g.T @ inverse(g) @ h
    k = x.T @ x
    kap = 2.
    assert np.linalg.eigvalsh(k-jh/kap)[0] > -1e-10
    assert np.linalg.eigvalsh(k-kap*jh)[-1] < 1e-10
    eps = .01
    delta = eps/(100*kap**3)

    def perturb(m, symmetric=False):
        noise = rng.normal(size=m.shape)
        if symmetric:
            noise += noise.T
        return m + delta*noise/norm(noise)

    k0, x0, j0 = perturb(k, True), perturb(x), perturb(jg, True)
    for count, scale in [(0, 1.), (1, 1e-4), (16, 1.), (16, 1e4)]:
        e = f[:, cut_edges[:count]] * scale
        aug = np.column_stack((g, e))
        small = np.column_stack((h, e))[terminals]
        r = np.linalg.pinv(small, rcond=1e-12)
        q = np.eye(small.shape[1])-r@small
        idx = h.shape[1]
        errors = []
        for mode in ("proj", "point"):
            a = np.zeros(g.shape[1])
            if mode == "proj":
                a[::7] = rng.normal(size=len(a[::7]))
                d = rng.normal(size=count)
                b = e @ d
                budget = norm(np.r_[a, d])
            else:
                b = h @ rng.normal(size=idx)
                if count:
                    b += f[:, cut_edges[0]]
            want = np.linalg.lstsq(aug, g@a+b, rcond=1e-12)[0]
            if mode == "point":
                budget = norm(want)
            wf = r @ b[terminals]
            w = wf.copy()
            for _ in range(320):
                grad = w.copy()
                grad[:idx] += (k0-jh) @ w[:idx] + x0.T @ a
                w = wf + q @ (w-wf-grad/(2*kap))
            got = np.r_[j0@a + x0@w[:idx], w[idx:]]
            errors.append(norm(got-want)/budget)
            assert errors[-1] < eps
        print("rewire edges=%d conductance=%.0e proj_err=%.3g point_err=%.3g" %
              (count, scale**2, *errors))


if __name__ == "__main__":
    example()
    cut()
    rewire()
