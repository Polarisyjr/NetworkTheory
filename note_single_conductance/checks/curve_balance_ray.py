"""Exact linear-potential weights and a floating point interval diagnostic."""
from collections import Counter
from fractions import Fraction as Q

from random_curve import projection


def rates(edges, costs, weights, potential):
    return [Q(u, w) * (potential[i] - potential[j] - c)
            for (i, j, u), c, w in zip(edges, costs, weights)]


def balanced(edges, speed):
    # Keys include the frequency. Zero-speed coordinates stay at half capacity.
    div = Counter()
    for (i, j, u), q in zip(edges, speed):
        if q:
            div[abs(q), i] += u if q > 0 else -u
            div[abs(q), j] -= u if q > 0 else -u
    return not any(div.values())


def fit(edges, costs, potential, groups):
    """Minimum mass for each prescribed common absolute rate, w >= 1."""
    if len(edges) != len(costs) or len(groups) != len(edges):
        raise ValueError('dimension mismatch')
    raw = rates(edges, costs, [1]*len(edges), potential)
    level = {}
    for group, q in zip(groups, raw):
        if q:
            level[group] = min(level.get(group, abs(q)), abs(q))
    w = [abs(q)/level[group] if q else Q(1) for group, q in zip(groups, raw)]
    if not balanced(edges, rates(edges, costs, w, potential)):
        raise ValueError('unbalanced rates')
    return w


def initial_rates(n, edges, costs, weights):
    # 8 w/u^2 is the center Hessian, g'(0) = 1/8.
    h = [Q(8*w, u*u) for (_, _, u), w in zip(edges, weights)]
    tangent = projection(n, edges, h, [-Q(c) for c in costs])
    return [Q(8*v, u) for v, (_, _, u) in zip(tangent, edges)]


def mixed_chains(chains):
    """Items are (start, end, intermediate vertices, orientation signs).
    Every intermediate vertex must be private. Return unit edges and slopes.
    """
    terminals = {v for i, j, _, _ in chains for v in (i, j)}
    p = dict.fromkeys(terminals, Q(0))
    raw = []
    for a, b, internal, signs in chains:
        if len(signs) != len(internal)+1 or set(signs) != {-1, 1}:
            raise ValueError('need a mixed chain')
        r = Q(sum(signs), len(signs))
        vertices = [a, *internal, b]
        for step, (i, j, s) in enumerate(zip(vertices, vertices[1:], signs), 1):
            if step < len(signs) and j in p:
                raise ValueError('shared internal vertex')
            pred = p[i]+s-r
            if j in p and p[j] != pred:
                raise ValueError('inconsistent slope')
            p[j] = pred
            raw.append((i, j, 1) if s > 0 else (j, i, 1))
    return raw, p


def jet(lam, mid, radius, degree):
    # Coefficients of 1/2 + g(lam*(mid + radius*z)), increasing powers.
    import numpy as np
    a, b = lam*mid, lam*radius
    rad = [np.sqrt(4+a*a)]
    out = [a/(4+2*rad[0])]
    for k in range(1, degree+1):
        rhs = 2*a*b if k == 1 else b*b if k == 2 else 0
        rad.append((rhs-sum(rad[j]*rad[k-j] for j in range(1, k)))/(2*rad[0]))
        num = (b if k == 1 else 0)-2*sum(rad[j]*out[k-j] for j in range(1, k+1))
        out.append(num/(4+2*rad[0]))
    out[0] = .5+out[0]
    return np.array(out)


def interval(D, u, w, lam, mid, radius, degree=32):
    """One fixed metric per interval. Dense SVD is a small-graph oracle."""
    import numpy as np
    a = np.sqrt(w)*(1+abs(lam)*mid)/u
    _, s, vt = np.linalg.svd(D/a, full_matrices=False)
    v = vt[s > 1.e-12*s[0]]
    coeff = jet(lam, mid, radius, degree)
    # Projecting the constant half vector is unnecessary.
    coeff[0] -= .5
    norms = np.linalg.norm((coeff*(a*u)) @ v.T, axis=1)
    tail = 2*np.linalg.norm(a*u)*(.5**degree)
    return sum(norms)+tail, 4*sum(k*z for k,z in enumerate(norms))+4*(degree+2)*tail


def from_binary_optimum(n, edges, cost, x):
    """Unit capacities, integer costs. Dense difference-constraint reference."""
    if not all(u == 1 for _, _, u in edges) or not all(t in (0, 1) for t in x):
        raise ValueError('binary case only')
    if len(x) != len(edges) or len(cost) != len(edges):
        raise ValueError('dimension mismatch')
    d = Counter()
    residual = []
    for (i, j, _), c, v in zip(edges, cost, x):
        d[i] += v
        d[j] -= v
        if v:
            i, j, c = j, i, -c
        residual.append((i, j, (n+1)*c-1))
    if any(d.values()):
        raise ValueError('infeasible')
    dist = [0]*n
    for _ in range(n):
        changed = False
        for i, j, c in residual:
            if dist[j] > dist[i]+c:
                dist[j] = dist[i]+c
                changed = True
        if not changed:
            break
    else:
        raise ValueError('not a unique optimum')
    p = [-Q(d, n+1) for d in dist]
    w = fit(edges, cost, p, [0]*len(edges))
    return p, w
