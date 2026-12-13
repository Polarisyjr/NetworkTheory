"""Independent exact Dinic max-flow / min-cut oracle for adversarial verification."""
from collections import deque


def dinic_maxflow(n, arcs, s=0, t=None):
    """Return (max_flow_value, flow_per_arc, min_cut_source_side)."""
    if t is None:
        t = n - 1
    assert 0 <= s < n and 0 <= t < n and s != t
    adj = [[] for _ in range(n)]
    # Store forward/backward residual edges.
    edges = []
    for idx, (u, v, cap) in enumerate(arcs):
        assert 0 <= u < n and 0 <= v < n and cap >= 0 and isinstance(cap, int)
        fwd = len(edges)
        edges.append([v, cap, idx, True])
        adj[u].append(fwd)
        rev = len(edges)
        edges.append([u, 0, idx, False])
        adj[v].append(rev)

    flow_val = 0
    while True:
        level = [-1] * n
        level[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for ei in adj[u]:
                v, rem, _, _ = edges[ei]
                if rem > 0 and level[v] == -1:
                    level[v] = level[u] + 1
                    q.append(v)
        if level[t] == -1:
            break
        it = [0] * n

        def dfs(u, pushed):
            if u == t or pushed == 0:
                return pushed
            while it[u] < len(adj[u]):
                ei = adj[u][it[u]]
                v, rem, _, _ = edges[ei]
                if rem > 0 and level[v] == level[u] + 1:
                    tr = dfs(v, min(pushed, rem))
                    if tr > 0:
                        edges[ei][1] -= tr
                        edges[ei ^ 1][1] += tr
                        return tr
                it[u] += 1
            return 0

        while True:
            pushed = dfs(s, 1 << 60)
            if pushed == 0:
                break
            flow_val += pushed

    # Extract flow per original arc and residual reachability min-cut.
    flow = [0] * len(arcs)
    for idx, (u, v, cap) in enumerate(arcs):
        flow[idx] = cap - edges[2 * idx][1]

    # BFS on residual graph for min-cut.
    seen = {s}
    q = deque([s])
    while q:
        u = q.popleft()
        for ei in adj[u]:
            v, rem, _, _ = edges[ei]
            if rem > 0 and v not in seen:
                seen.add(v)
                q.append(v)
    assert t not in seen
    verify_certificate(n, arcs, s, t, flow_val, flow, seen)
    return flow_val, flow, seen


def verify_certificate(n, arcs, s, t, val, flow, cut_s):
    """Independent soundness check of an integer max-flow / min-cut certificate."""
    assert isinstance(val, int) and val >= 0
    assert len(flow) == len(arcs)
    assert s in cut_s and t not in cut_s and cut_s <= set(range(n))
    bal = [0] * n
    cut_cap = 0
    for f, (u, v, cap) in zip(flow, arcs):
        assert isinstance(f, int) and 0 <= f <= cap, f'Box violated: {f} not in [0, {cap}]'
        bal[u] += f
        bal[v] -= f
        if u in cut_s and v not in cut_s:
            cut_cap += cap
    expected = [0] * n
    expected[s] = val
    expected[t] = -val
    assert bal == expected, f'Conservation violated: {bal} != {expected}'
    assert cut_cap == val, f'Weak/strong duality violated: cut={cut_cap} != flow={val}'
    return True
