"""Independent brute-force test of the M101 reduction + recovery (end_to_end sec 1, 7).
Stdlib only, exact integer/Fraction arithmetic."""
import random, sys, itertools
from fractions import Fraction as Fr
from collections import deque

def maxflow(n, arcs, s, t):
    # plain Edmonds-Karp on original graph; returns value
    cap = {}
    adj = [[] for _ in range(n)]
    E = []
    for (a, b, u) in arcs:
        E.append([a, b, u]); E.append([b, a, 0])
        adj[a].append(len(E)-2); adj[b].append(len(E)-1)
    val = 0
    while True:
        par = {s: None}; q = deque([s])
        while q and t not in par:
            v = q.popleft()
            for i in adj[v]:
                if E[i][2] > 0 and E[i][1] not in par:
                    par[E[i][1]] = i; q.append(E[i][1])
        if t not in par: return val
        v = t; bott = None; path = []
        while par[v] is not None:
            i = par[v]; path.append(i); bott = E[i][2] if bott is None else min(bott, E[i][2]); v = E[i][0]
        for i in path:
            E[i][2] -= bott; E[i ^ 1][2] += bott
        val += bott

def build(n, arcs, s, t):
    U = sum(u for _, _, u in arcs)
    aug = list(arcs) + [(t, s, U)]
    l = len(aug)
    N = n + l + 1
    o = N - 1
    p = [0] * N
    T = []  # transshipment arcs (tail, head, base cost)
    for i, (a, b, u) in enumerate(aug):
        e = n + i
        p[b] += u           # supply of left node = IN capacity
        p[e] -= u
        T.append((a, e, 1 if i == l - 1 else 2))
        T.append((b, e, 2))
    for v in range(N - 1):
        T.append((v, o, 4 * U + 1)); T.append((o, v, 4 * U + 1))
    assert sum(p) == 0
    return U, aug, N, o, p, T

def mincost(N, arcs, cost, d):
    """successive shortest paths, uncapacitated arcs, integer data. returns flow list, potentials y (dual optimal)."""
    m = len(arcs)
    f = [0] * m
    exc = list(d)
    INF = float('inf')
    def bf(sources):
        dist = [INF] * N; pe = [None] * N
        for v in sources: dist[v] = 0
        for it in range(N + 1):
            ch = False
            for i, (a, b) in enumerate(arcs):
                if dist[a] + cost[i] < dist[b]:
                    dist[b] = dist[a] + cost[i]; pe[b] = (i, +1); ch = True
                if f[i] > 0 and dist[b] - cost[i] < dist[a]:
                    dist[a] = dist[b] - cost[i]; pe[a] = (i, -1); ch = True
            if not ch: break
        else:
            raise RuntimeError("negative cycle")
        return dist, pe
    while True:
        src = [v for v in range(N) if exc[v] > 0]
        if not src: break
        # pick one source at a time (keeps it simple)
        s0 = src[0]
        dist, pe = bf([s0])
        tg = min((v for v in range(N) if exc[v] < 0), key=lambda v: dist[v])
        assert dist[tg] < INF
        # path
        path = []; v = tg
        while v != s0:
            i, sg = pe[v]; path.append((i, sg)); v = arcs[i][0] if sg == 1 else arcs[i][1]
        amt = min(exc[s0], -exc[tg])
        for i, sg in path:
            if sg == -1: amt = min(amt, f[i])
        for i, sg in path: f[i] += sg * amt
        exc[s0] -= amt; exc[tg] += amt
    return f

def dual_from_flow(N, arcs, cost, f, root):
    INF = float('inf')
    dist = [INF] * N; dist[root] = 0
    for it in range(N + 1):
        ch = False
        for i, (a, b) in enumerate(arcs):
            if dist[a] + cost[i] < dist[b]: dist[b] = dist[a] + cost[i]; ch = True
            if f[i] > 0 and dist[b] - cost[i] < dist[a]: dist[a] = dist[b] - cost[i]; ch = True
        if not ch: break
    else: raise RuntimeError("neg cycle => flow not optimal")
    assert all(x < INF for x in dist)
    return [-x for x in dist]

def is_spanning_tree(N, arcs, I):
    if len(I) != N - 1: return False
    par = list(range(N))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for i in I:
        a, b = arcs[i]; ra, rb = find(a), find(b)
        if ra == rb: return False
        par[ra] = rb
    return True

def tree_solve(N, arcs, I, sup, root):
    """unique signed flow on tree I with divergence(out-in)=sup"""
    adj = [[] for _ in range(N)]
    for i in I:
        a, b = arcs[i]; adj[a].append((b, i, +1)); adj[b].append((a, i, -1))
    order = [root]; par = {root: None}
    for v in order:
        for (u, i, sg) in adj[v]:
            if u not in par: par[u] = (v, i, -sg); order.append(u)
    assert len(order) == N
    r = list(sup); x = {}
    for u in reversed(order[1:]):
        v, i, sg = par[u]
        # arc i: if sg==+1 then arc goes u->v (tail u)
        x[i] = sg * r[u]; r[v] += r[u]
    assert r[root] == 0
    return x

def trial(rng, n, arcs, s, t, stats, rmult=1):
    U, aug, N, o, p, T = build(n, arcs, s, t)
    arcsT = [(a, b) for a, b, _ in T]; w = [c for _, _, c in T]
    m = len(T)
    assert m == 2 * len(aug) + 2 * (N - 1)
    d = [N * p[v] + 1 for v in range(N)]; d[o] -= N
    assert sum(d) == 0
    # every proper nonempty subset unbalanced: by residues, trivially; check a few
    r = 1
    while r < 8 * m: r *= 2
    r *= rmult
    D = sum(abs(x) for x in d) // 2
    A = 1 + r * (N - 1) * D
    assert A > (m + 1) * r
    c = [A * w[i] + rng.randint(1, r) for i in range(m)]
    Smax = A * (4 * U + 1) + r
    # (0) unperturbed optimum equals 4U - maxflow
    F = maxflow(n, arcs, s, t)
    f0 = mincost(N, arcsT, w, p)
    opt0 = sum(a * b for a, b in zip(f0, w))
    assert opt0 == 4 * U - F, (opt0, U, F)
    # (1) perturbed optimum
    f = mincost(N, arcsT, c, d)
    O = sum(a * b for a, b in zip(f, c))
    assert O <= 2 * Smax * D
    y = dual_from_flow(N, arcsT, c, f, o)
    assert sum(a * b for a, b in zip(d, y)) == O  # strong duality
    slack = [c[i] - y[arcsT[i][0]] + y[arcsT[i][1]] for i in range(m)]
    assert min(slack) >= 0
    supp = [i for i in range(m) if f[i] > 0]
    stats['trials'] += 1
    tie = False
    if not is_spanning_tree(N, arcsT, supp):
        tie = True
    else:
        # tree potentials => reduced costs of non-tree arcs
        # y is tight on supp, so y is the tree potential (unique up to shift)
        if any(slack[i] == 0 for i in range(m) if i not in set(supp)): tie = True
    if tie:
        stats['tie'] += 1
        return
    Tset = set(supp)
    assert all(slack[i] >= 1 for i in range(m) if i not in Tset)
    assert all(1 <= f[i] <= D for i in supp)
    # (2) scan with noisy potential: total tree slack error <= 1/8, slack may go negative
    for rep in range(3):
        # choose tree slacks s_j with sum |s_j| <= 1/8 (random signs), integrate potential on tree
        raw = [Fr(rng.randint(-1000, 1000)) for _ in supp]
        tot = sum(abs(x) for x in raw) or 1
        tgt = {i: x / tot / 8 for i, x in zip(supp, raw)}
        # potential y' with c - dy' = tgt on tree: solve by tree walk
        adj = [[] for _ in range(N)]
        for i in supp:
            a, b = arcsT[i]; adj[a].append((b, i, 1)); adj[b].append((a, i, -1))
        yy = {o: Fr(0)}; st = [o]
        while st:
            v = st.pop()
            for (u, i, sg) in adj[v]:
                if u not in yy:
                    # arc a->b: y_a - y_b = c - s
                    if sg == 1: yy[u] = yy[v] - (c[i] - tgt[i])   # v=a,u=b
                    else: yy[u] = yy[v] + (c[i] - tgt[i])        # v=b,u=a
                    st.append(u)
        sl = [c[i] - yy[arcsT[i][0]] + yy[arcsT[i][1]] for i in range(m)]
        scan = {i for i in range(m) if 2 * sl[i] < 1}
        assert scan == Tset, "scan mismatch"
        assert min(sl[i] for i in range(m) if i not in Tset) >= Fr(7, 8)
    # (3) restore original supplies on the tree
    g = tree_solve(N, arcsT, supp, p, o)
    assert all(v >= 0 for v in g.values()), "negative restored flow"
    for i, fi in zip(supp, [f[i] for i in supp]):
        assert abs(fi - N * g[i]) < N
    gfull = [g.get(i, 0) for i in range(m)]
    # artificial arcs zero
    assert all(gfull[i] == 0 for i in range(2 * len(aug), m)), "artificial arc used"
    costg = sum(a * b for a, b in zip(gfull, w))
    assert costg == opt0, "restored flow not optimal for original costs"
    x = [gfull[2 * i] for i in range(len(arcs))]
    Fret = gfull[2 * len(arcs)]
    assert Fret == F, "return flow != maxflow"
    for i, (a, b, u) in enumerate(arcs):
        assert 0 <= x[i] <= u and gfull[2 * i] + gfull[2 * i + 1] == u
    div = [0] * n
    for i, (a, b, u) in enumerate(arcs):
        div[a] += x[i]; div[b] -= x[i]
    assert div == [F * ((v == s) - (v == t)) for v in range(n)]
    stats['ok'] += 1

def main():
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    stats = dict(trials=0, tie=0, ok=0)
    cnt = 0
    special = [
        (2, [], 0, 1), (2, [(0, 1, 0)], 0, 1), (2, [(0, 1, 3)], 0, 1), (2, [(1, 0, 3)], 0, 1),
        (2, [(0, 1, 2), (0, 1, 1), (1, 0, 2)], 0, 1), (2, [(0, 0, 2), (0, 1, 1)], 0, 1),
        (3, [(0, 1, 2), (1, 2, 1), (2, 0, 5), (1, 0, 4)], 0, 2),
        (3, [(1, 2, 2)], 0, 2), (3, [(0, 1, 2)], 0, 2), (4, [(0, 1, 2), (2, 3, 2)], 0, 3),
        (3, [(0, 1, 0), (1, 2, 0)], 0, 2), (3, [(2, 1, 3), (1, 0, 3)], 0, 2),
    ]
    for (n, arcs, s, t) in special:
        for _ in range(10):
            trial(rng, n, arcs, s, t, stats)
    for it in range(int(sys.argv[2]) if len(sys.argv) > 2 else 600):
        n = rng.randint(2, 6)
        m0 = rng.randint(0, 10)
        arcs = []
        for _ in range(m0):
            a = rng.randrange(n); b = rng.randrange(n)
            arcs.append((a, b, rng.choice([0, 0, 1, 1, 2, 3, 5])))
        s, t = rng.sample(range(n), 2)
        trial(rng, n, arcs, s, t, stats)
    print(stats, "tie rate", stats['tie'] / stats['trials'])

main()
