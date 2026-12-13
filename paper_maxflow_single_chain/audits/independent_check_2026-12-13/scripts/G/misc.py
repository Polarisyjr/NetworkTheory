import random, math, itertools
from fractions import Fraction as Fr
rng = random.Random(7)
# (1) per-arc truncated-barrier inequality (M281.arc) and far-stage per-arc inequalities, random stress incl. truncated region
def L(s, tau):
    u = max(s, tau); return math.log(u) + s / u - 1
bad = 0
for it in range(400000):
    tau = 10.0 ** rng.uniform(-6, -1)
    J = rng.choice([8, 24, 64, 1000])
    s = rng.choice([rng.uniform(-3 * tau, 3 * tau), 10.0 ** rng.uniform(-7, 3), -10.0 ** rng.uniform(-9, -2)])
    f = 1 / max(s, tau)
    h = f / (1 + rng.uniform(-1, 1) / (16 * J))      # |f-h| <= h/(16J)
    assert abs(f - h) <= h / (16 * J) * (1 + 1e-12)
    z = rng.choice([-1, 1]) * rng.uniform(0, 1) / (8 * J * h)   # |z| h <= 1/(8J)
    lhs = L(s + z, tau) - L(s, tau)
    rhs = z * h - abs(z) * h / (16 * J) - 2 * (abs(z) * h) ** 2
    if lhs < rhs - 1e-9 * max(1, abs(lhs)): bad += 1
    # exact tangent bound
    if lhs < z / max(s + z, tau) - 1e-9 * max(1, abs(lhs)): bad += 1
    # far-stage per-arc: b = log2 S with tau = S^-32
    b = -math.log2(tau) / 32
    sstar = rng.choice([0.0, 10.0 ** rng.uniform(-8, 3)])
    if h * max(s - sstar, 0) > 16 / 15 + 1e-12: bad += 1
    if s <= 1 / tau and -L(s, tau) > 32 * b + 1 + 2 * h * abs(s - sstar) + 1e-9: bad += 1
print("per-arc violations:", bad)

# (2) exact tie probability on a tiny transshipment instance, all perturbation vectors
def tie_prob(N, arcs, base, d, r):
    m = len(arcs)
    # enumerate spanning trees and their (signed) tree flows; keep feasible ones (vertices)
    verts = set()
    for I in itertools.combinations(range(m), N - 1):
        par = list(range(N))
        def find(x):
            while par[x] != x: x = par[x]
            return x
        ok = True
        for i in I:
            a, bb = arcs[i]; ra, rb = find(a), find(bb)
            if ra == rb: ok = False; break
            par[ra] = rb
        if not ok: continue
        adj = [[] for _ in range(N)]
        for i in I:
            a, bb = arcs[i]; adj[a].append((bb, i, 1)); adj[bb].append((a, i, -1))
        order = [0]; p = {0: None}
        for v in order:
            for (u, i, sg) in adj[v]:
                if u not in p: p[u] = (v, i, -sg); order.append(u)
        rr = list(d); x = [0] * m
        for u in reversed(order[1:]):
            v, i, sg = p[u]; x[i] = sg * rr[u]; rr[v] += rr[u]
        if min(x) >= 0: verts.add(tuple(x))
    verts = list(verts)
    ties = 0; tot = 0
    for eta in itertools.product(range(1, r + 1), repeat=m):
        c = [base[i] + eta[i] for i in range(m)]
        vals = [sum(a * bb for a, bb in zip(v, c)) for v in verts]
        mn = min(vals)
        ties += (sum(1 for x in vals if x == mn) >= 2); tot += 1
    return ties / tot, m / r, len(verts)

N = 4
arcs = [(0, 1), (0, 2), (1, 2), (2, 1), (1, 3), (2, 3), (0, 3)]
for d in ([3, 0, 0, -3], [2, 1, -1, -2], [5, 1, 1, -7]):
    for base in ([0] * 7, [3, 3, 0, 0, 3, 3, 6]):
        for r in (2, 3, 4):
            print(d, base, r, tie_prob(N, arcs, base, d, r))
