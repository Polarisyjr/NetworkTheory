"""Central path of the log-barrier for min-cost flow and its l_inf segment complexity N_inf.

Problem:  min c.x  s.t.  B x = d,  0 <= x <= u.    Central path x(mu) = argmin c.x/mu - sum log x - sum log(u-x).
Metric:   D(x, y) = max_e max( |log(x_e/y_e)|, |log((u_e-x_e)/(u_e-y_e))| )   (sup of log-slack changes).
N_inf(rho) = number of pieces in a greedy cover of the path (mu from mu_max down to mu_min) by pieces whose points are
within rho/2 of the piece's first point (so piece diameter <= rho).  Any method whose iterates stay within the
rho/4-neighbourhood of the path and move <= rho/4 per step needs >= N_inf(rho) steps (up to constants); following the
path by chords needs about N_inf steps.
"""
import math

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def incidence(n, E):
    m = len(E)
    rows = np.concatenate([E[:, 1], E[:, 0]])
    cols = np.concatenate([np.arange(m), np.arange(m)])
    vals = np.concatenate([np.ones(m), -np.ones(m)])
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, m))


NEWTON = [0]


def newton_center(B, c, u, mu, x, tol=1e-9, maxit=200):
    """Minimise c.x/mu - sum log x - sum log(u-x) on {Bx = Bx_start}.  B has last row dropped (grounded)."""
    for _ in range(maxit):
        NEWTON[0] += 1
        g = c / mu - 1.0 / x + 1.0 / (u - x)
        h = 1.0 / x ** 2 + 1.0 / (u - x) ** 2
        Hi = 1.0 / h
        L = (B.multiply(Hi[None, :]) @ B.T).tocsc()
        y = spla.spsolve(L, B @ (Hi * g))
        dx = -Hi * (g - B.T @ y)
        lam2 = float(dx @ (h * dx))
        if lam2 < tol:
            return x, True
        # damped Newton step, keep strictly interior
        t = 1.0 / (1.0 + math.sqrt(lam2)) if lam2 > 0.25 else 1.0
        neg, pos = dx < 0, dx > 0
        tmax = min(np.min(-x[neg] / dx[neg]) if neg.any() else np.inf,
                   np.min((u - x)[pos] / dx[pos]) if pos.any() else np.inf)
        t = min(t, 0.95 * tmax)
        x = x + t * dx
    return x, lam2 < 1e-6


def dist(x, y, u):
    return float(max(np.max(np.abs(np.log(x / y))), np.max(np.abs(np.log((u - x) / (u - y))))))


def trace(n, E, c, u, x0, gap_target=1e-2, rho=0.5, fine=0.05):
    """Trace the central path from (near) the analytic centre down to duality gap 2 m mu <= gap_target."""
    m = len(E)
    B = incidence(n, E)[:-1]                      # ground the last vertex (graph assumed connected)
    mu = 1e3 * (np.abs(c).max() + 1) * float(u.sum())
    x, ok = newton_center(B, c, u, mu, x0.copy())
    assert ok
    mu_min = gap_target / (2 * m)
    pts, mus = [x.copy()], [mu]
    factor = 0.5
    complete = True
    while mu > mu_min:
        nmu = max(mu * factor, mu_min * 0.999)
        nx, ok = newton_center(B, c, u, nmu, x.copy())
        if not ok or dist(nx, x, u) > fine:
            factor = 1 - (1 - factor) / 2
            if 1 - factor < 1e-9:
                complete = False
                break
            continue
        x, mu = nx, nmu
        pts.append(x.copy())
        mus.append(mu)
        if dist(pts[-1], pts[-2], u) < fine / 4:
            factor = max(0.5, 1 - (1 - factor) * 2)
    # greedy cover
    pieces, start = 1, 0
    for i in range(1, len(pts)):
        if dist(pts[i], pts[start], u) > rho / 2:
            pieces += 1
            start = i
    length = sum(dist(pts[i], pts[i - 1], u) for i in range(1, len(pts)))
    return dict(N_inf=pieces, L_inf=length, samples=len(pts), log_mu_range=math.log(mus[0] / mus[-1]),
                x_final=x, complete=complete, mu_end=mus[-1])


def trace_box(n, E, c, lo, hi, f0, **kw):
    """lo <= x <= hi version: shift x' = x - lo.  Also returns the total number of Newton (Laplacian) solves."""
    NEWTON[0] = 0
    r = trace(n, np.asarray(E), np.asarray(c, float), np.asarray(hi, float) - np.asarray(lo, float),
              np.asarray(f0, float) - np.asarray(lo, float), **kw)
    r["newton"] = NEWTON[0]
    return r
