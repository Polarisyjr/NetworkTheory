"""Outer-iteration count of a potential-reduction IPM whose steps live in an alpha-balanced residual box.

Potential  Phi(f) = q log(c.f - F*) - sum log s+ - sum log s-,   q = 2m.
Step:      Delta = argmin { g.Delta : B Delta = 0,  -beta*min(s-, alpha s+) <= Delta <= beta*min(s+, alpha s-) }
           (an exact LP oracle; beta = 1/4), followed by backtracking line search on the true Phi.
alpha = 1   : symmetric box (each slack moves by at most a factor 1 +- 1/4)
alpha = inf : one-sided residual box (folklore O(log(mU)) iterations)
The point: on an alpha-balanced residual graph, approximate flow problems are solvable in O~(m poly(alpha))
(Ene-Miller-Pachocki-Sidford 2016), so polylog iterations at alpha = polylog would be interesting.
"""
import math
import sys

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog


def incidence(n, E):
    m = len(E)
    rows = np.concatenate([E[:, 1], E[:, 0]]); cols = np.concatenate([np.arange(m), np.arange(m)])
    return sp.csr_matrix((np.concatenate([np.ones(m), -np.ones(m)]), (rows, cols)), shape=(n, m))


def optimum(n, E, c, lo, hi, f0):
    B = incidence(n, E)
    r = linprog(c, A_eq=B, b_eq=B @ f0, bounds=list(zip(lo, hi)), method="highs")
    assert r.status == 0
    return float(r.fun)


def run(n, E, c, lo, hi, f0, alpha, eps=1e-3, beta=0.25, max_it=3000, q=None, junk=None):
    """junk = None (exact LP step) or a numpy Generator: degrade each step to a 3/4-approximate one by mixing in a random box vertex."""
    E = np.asarray(E); c = np.asarray(c, float); lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    f = np.asarray(f0, float).copy(); m = len(E)
    B = incidence(n, E); Fstar = optimum(n, E, c, lo, hi, f)
    q = q or 2.0 * m
    gap0 = c @ f - Fstar

    def phi(x):
        sp_, sm_ = hi - x, x - lo
        if np.any(sp_ <= 0) or np.any(sm_ <= 0) or c @ x - Fstar <= 0:
            return math.inf
        return q * math.log(c @ x - Fstar) - np.log(sp_).sum() - np.log(sm_).sum()

    ratios = []
    for it in range(max_it):
        gap = c @ f - Fstar
        if it > 0:
            ratios.append(gap / prev_gap)
        prev_gap = gap
        if gap <= eps * gap0:
            run.ratios = ratios
            return it, gap / gap0
        sp_, sm_ = hi - f, f - lo
        g = (q / gap) * c + 1.0 / sp_ - 1.0 / sm_
        up = beta * np.minimum(sp_, alpha * sm_); dn = beta * np.minimum(sm_, alpha * sp_)
        r = linprog(g, A_eq=B, b_eq=np.zeros(n), bounds=list(zip(-dn, up)), method="highs")
        if r.status != 0:
            return None, gap / gap0
        d = r.x
        if junk is not None:
            v = float(g @ d)
            z = linprog(junk.normal(size=m), A_eq=B, b_eq=np.zeros(n), bounds=list(zip(-dn, up)), method="highs").x
            gz = float(g @ z)
            if v < 0 and gz > v:
                lam = min(1.0, -0.25 * v / (gz - v))
                d = d + lam * (z - d)
        cur, eta = phi(f), 1.0
        while eta > 1e-12 and phi(f + eta * d) >= cur:
            eta *= 0.5
        if eta <= 1e-12:
            return None, gap / gap0
        f = f + eta * d
    return None, (c @ f - Fstar) / gap0
