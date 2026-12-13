"""M49 exact outer reduction. Supply a promised weak solver as an argument.

Arcs are (tail, head, capacity). Vertex labels are 0,...,n-1.
All arithmetic is integral apart from the caller's candidate (use Fraction).
"""
from math import floor


def div(n, arcs, x):
    assert len(x) == len(arcs)
    d = [0] * n
    for (a, b, _), z in zip(arcs, x):
        d[a] += z
        d[b] -= z
    return d


def residual(n, arcs, x, b):
    assert n == len(b)
    return [target - actual for target, actual in zip(b, div(n, arcs, x))]


def mass(d):
    assert sum(d) == 0
    return sum(max(v, 0) for v in d)


def round_deficit(n, arcs, num, den, demand):
    """Round a dyadic box point without increasing its L1 deficit."""
    assert den >= 1 and not den & (den - 1)
    original_den = den
    r = residual(n, arcs, num, [den * z for z in demand])
    # Add signed v -> hub coordinates so all divergences are even for den > 1.
    ends = [(a, b) for a, b, _ in arcs] + [(v, n) for v in range(n)]
    m = len(arcs)
    x = num + r
    while den > 1:
        adj = [[] for _ in range(n + 1)]
        for i, (a, b) in enumerate(ends):
            if x[i] % 2:
                adj[a].append(i)
                adj[b].append(i)
        delta = [0] * len(x)
        for root in range(n + 1):
            v = root
            while adj[v]:
                i = adj[v].pop()
                if delta[i]:
                    continue
                a, b = ends[i]
                delta[i] = 1 if v == a else -1
                v = b if v == a else a
            assert v == root
        if sum(abs(x[i] + delta[i]) for i in range(m, len(x))) > sum(map(abs, x[m:])):
            delta = [-z for z in delta]
        x = [(z + d) // 2 for z, d in zip(x, delta)]
        den //= 2
        assert residual(n, arcs, x[:m], [den * z for z in demand]) == x[m:]
        assert all(0 <= z <= den * u for z, (_, _, u) in zip(x, arcs))
    assert mass(x[m:]) * original_den <= mass(r)
    return x[:m]


def step(n, arcs, flow, demand, oracle, rho):
    d = residual(n, arcs, flow, demand)
    B = mass(d)
    assert B > 0 and isinstance(rho, int) and rho >= 1
    s, t = n, n + 1
    ext = []
    for (a, b, u), f in zip(arcs, flow):
        ext.extend([(a, b, u - f), (b, a, f)])
    ext.extend((s, v, z) if z > 0 else (v, t, -z) for v, z in enumerate(d) if z)
    M = n + 2 + len(ext)
    K = 1 << (4 * rho * M - 1).bit_length()
    den = 2 * K
    scaled = [den * min(B, u) for _, _, u in ext]
    graph = [(a, b, (z + B - 1) // B) for (a, b, _), z in zip(ext, scaled)]
    x = oracle(n + 2, graph, s, t, K, rho)
    if x is None:
        return None
    P = mass(residual(n + 2, graph, x, [0] * n + [K, -K]))
    P += sum(max(0, -z, z - u) for z, (_, _, u) in zip(x, graph))
    if rho * P > (rho - 1) * K:
        return None
    a = [max(0, min(floor(z), u // B)) for z, u in zip(x, scaled)]
    num = [den * f + B * (a[2*i] - a[2*i+1]) for i, f in enumerate(flow)]
    raw = mass(residual(n, arcs, num, [den * z for z in demand]))
    assert raw <= B * (K + P + M)
    new = round_deficit(n, arcs, num, den, demand)
    after = mass(residual(n, arcs, new, demand))
    assert after * den <= raw and 8 * rho * after <= (8 * rho - 3) * B
    return new


def feasible(n, arcs, demand, oracle, rho=2):
    """None proves infeasibility only under the promised oracle guarantee."""
    if sum(demand):
        return None
    flow = [0] * len(arcs)
    while mass(residual(n, arcs, flow, demand)):
        flow = step(n, arcs, flow, demand, oracle, rho)
        if flow is None:
            return None
    return flow


def maxflow(n, arcs, s, t, oracle, rho=2):
    assert s != t
    lo, hi = 0, 1 + sum(u for a, _, u in arcs if a == s)
    best = [0] * len(arcs)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        d = [0] * n
        d[s], d[t] = mid, -mid
        x = feasible(n, arcs, d, oracle, rho)
        if x is None:
            hi = mid
        else:
            lo, best = mid, x
    # Independent certificate. This also catches an underestimated answer.
    adj = [[] for _ in range(n)]
    for (a, b, u), z in zip(arcs, best):
        if z < u:
            adj[a].append(b)
        if z:
            adj[b].append(a)
    reachable = {s}
    stack = [s]
    while stack:
        for b in adj[stack.pop()]:
            if b not in reachable:
                reachable.add(b)
                stack.append(b)
    if t in reachable:
        raise ValueError("Missing cut certificate: check the oracle")
    return lo, best, reachable
