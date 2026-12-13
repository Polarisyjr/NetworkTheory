"""Referee re-implementation of the terminal transport (M183): multi-source shortest augmenting
paths on an undirected capacitated multigraph with integer demands; compare with brute-force cuts."""
import random, itertools
from collections import deque

def transport(n, edges, d):
    # edges: list (a,b,C) ; d: integer demand, sum 0 ; flow f_e signed along a->b
    f = [0]*len(edges); r = list(d)
    adj = [[] for _ in range(n)]
    for k,(a,b,C) in enumerate(edges):
        if a != b:
            adj[a].append((b,k,1)); adj[b].append((a,k,-1))
    aug = 0; prev = None
    while True:
        src = [v for v in range(n) if r[v] > 0]
        if not src:
            assert all(x == 0 for x in r)
            return None, f, aug
        par = {v: None for v in src}; dist = {v: 0 for v in src}
        q = deque(src); end = None
        while q:                       # full BFS (for the monotonicity audit)
            u = q.popleft()
            if r[u] < 0 and end is None: end = u
            for v,k,s in adj[u]:
                if v not in par and s*f[k] < edges[k][2]:
                    par[v] = (u,k,s); dist[v] = dist[u]+1; q.append(v)
        full = [dist.get(v, n) for v in range(n)]
        if prev is not None:
            assert all(a >= b for a,b in zip(full, prev)), 'distance monotone'
        prev = full
        if end is None:
            return set(par), f, aug
        amt = -r[end]; v = end; path = []
        while par[v] is not None:
            u,k,s = par[v]; amt = min(amt, edges[k][2]-s*f[k]); path.append((k,s)); v = u
        amt = min(amt, r[v]); assert amt > 0
        for k,s in path: f[k] += s*amt
        r[v] -= amt; r[end] += amt; aug += 1
        assert aug <= n*(1+2*len(edges))

rng = random.Random(7); feas = viol = 0; worst = 0
for t in range(6000):
    n = rng.randrange(2, 9); m = rng.randrange(0, 14)
    edges = [(rng.randrange(n), rng.randrange(n), rng.choice([0,1,1,2,3,7,20])) for _ in range(m)]
    d = [0]*n
    for _ in range(rng.randrange(0, 6)):
        a,b = rng.randrange(n), rng.randrange(n); z = rng.randrange(1, 9); d[a] += z; d[b] -= z
    side, f, aug = transport(n, edges, d)
    worst = max(worst, aug/(n*(1+2*max(1,m))))
    # brute force all cuts
    bad = []
    for mask in range(1, 2**n-1):
        S = [v for v in range(n) if mask>>v & 1]
        dS = sum(d[v] for v in S)
        w = sum(C for a,b,C in edges if (mask>>a & 1) != (mask>>b & 1))
        if abs(dS) > w: bad.append((mask, dS, w))
    if side is None:
        feas += 1; assert not bad
        for k,(a,b,C) in enumerate(edges): assert abs(f[k]) <= C
    else:
        viol += 1
        dS = sum(d[v] for v in side)
        w = sum(C for a,b,C in edges if (a in side) != (b in side))
        assert dS > w and bad          # strictly passing, positive side
print('feasible', feas, 'violating', viol, 'max aug/bound', worst)
