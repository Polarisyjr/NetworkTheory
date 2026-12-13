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

