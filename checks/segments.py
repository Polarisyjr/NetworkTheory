"""M50 reference algorithm. Explicit paths and repeated shortest paths are
deliberately slow. Each group of equal lengths models one blocking phase.
"""
from heapq import heappush, heappop
from deficit import div


def solve(n, arcs, s, t, K, *, witness=None):
    assert K > 0 and K % 2 == 0 and s != t
    target = K // 2
    heavy = [u >= target for _, _, u in arcs]
    if witness is not None:
        assert all(0 <= z <= u for z, (_, _, u) in zip(witness, arcs))
        assert div(n, arcs, witness) == [2*K*((i == s)-(i == t)) for i in range(n)]
        volume = sum(z for z, big in zip(witness, heavy) if not big)
    x = [0] * len(arcs)
    chunks = []  # [path, remaining]
    F, levels, undos = 0, [], 0
    while F < target:
        adj = [[] for _ in range(n)]
        for i, (a, b, u) in enumerate(arcs):
            if heavy[i]:
                adj[a].append((b, 0, target, 'H', i))
            else:
                if x[i] < u:
                    adj[a].append((b, 1, u - x[i], '+', i))
                if x[i]:
                    adj[b].append((a, 1, x[i], '-', i))
        for i, (p, rem) in enumerate(chunks):
            if rem:
                adj[arcs[p[-1]][1]].append((arcs[p[0]][0], 1, rem, 'R', i))
        dist, prev = [n + 1] * n, [None] * n
        dist[s], heap = 0, [(0, s)]
        while heap:
            d, a = heappop(heap)
            if dist[a] != d:
                continue
            for b, length, cap, kind, i in adj[a]:
                if d + length < dist[b]:
                    dist[b] = d + length
                    prev[b] = (a, cap, kind, i)
                    heappush(heap, (dist[b], b))
        if prev[t] is None:
            assert witness is None
            return None, levels, undos
        d = dist[t]
        if not levels or d != levels[-1]:
            assert not levels or d > levels[-1]
            levels.append(d)
        C = sum(z for z, big in zip(x, heavy) if not big) + sum(w for _, w in chunks)
        assert C <= (2*d + 1) * F
        if witness is not None:
            assert d * (2*K - F) <= volume + C and d*K <= 2*volume + K
        path, q, b = [], target - F, t
        while b != s:
            b, cap, kind, i = prev[b]
            path.append((kind, i))
            q = min(q, cap)
        run = []
        for kind, i in reversed(path):
            if kind == 'H':
                x[i] += q
                run.append(i)
                continue
            if run:
                chunks.append([run, q])
                run = []
            if kind == 'R':
                undos += 1
                chunks[i][1] -= q
                for e in chunks[i][0]:
                    x[e] -= q
            else:
                x[i] += q if kind == '+' else -q
        if run:
            chunks.append([run, q])
        F += q
        assert all(0 <= z <= u for z, (_, _, u) in zip(x, arcs))
        assert div(n, arcs, x) == [F*((i == s)-(i == t)) for i in range(n)]
    return x, levels, undos


def oracle(n, arcs, s, t, K, rho):
    assert rho >= 2
    return solve(n, arcs, s, t, K)[0]
