"""M34 experiments. Original edges are (tail, head, capacity), s=0, t=n-1.
The step vector x includes the return edge last and equals 4 times the step.
"""
from collections import deque, Counter
from fractions import Fraction as Q


def div(n, edges, x):
    assert len(edges) == len(x)
    b = [0] * n
    for (i, j, _), f in zip(edges, x):
        b[i] += f
        b[j] -= f
    return b


def check(n, edges, x):
    assert all(0 <= f <= c for f, (_, _, c) in zip(x, edges))
    b = div(n, edges, x)
    assert b[0] >= 0 and b == [b[0]] + [0]*(n-2) + [-b[0]]
    return b[0]


def residual(edges, x):
    return [(a, b, r, i, sign)
            for i, ((u, v, c), f) in enumerate(zip(edges, x)) if u != v
            for a, b, r, sign in ((u, v, c-f, 1), (v, u, f, -1)) if r]


def reachable(n, edges, x):
    adj = [[] for _ in range(n)]
    for u, v, *_ in residual(edges, x):
        adj[u].append(v)
    seen, queue = {0}, [0]
    for u in queue:
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                queue.append(v)
    return seen


def normalize(n, residual_edges, B):
    K = 1 << (64*(len(residual_edges)+1)-1).bit_length()
    graph, refs = [], []
    for u, v, c, i, sign in residual_edges:
        cap = K*min(B, c)//B
        if cap:
            graph.append((u, v, cap))
            refs.append((i, sign))
    graph.append((n-1, 0, K))
    return graph, refs, K


def objective(graph, x, H):
    """Exact slow diagnostic. No denominator accumulation in the fast check."""
    m = len(graph)
    K = graph[-1][2]
    eps = Q(1, 16*K*K)
    J = linear = -Q(m, 2*H)*x[-1]
    for f, (_, _, c) in zip(x, graph):
        z = Q(abs(f), 4*(c if f >= 0 else eps))
        assert 0 <= z <= Q(1, 4)
        J += z + Q(4, 3)*z*z
        linear += Q(4, 3)*z
    return J, linear


def round_circulation(n, graph, nums, den, penalty):
    """Two opposite Euler roundings. Prefer large return minus negative mass."""
    assert den > 0 and den & (den-1) == 0
    assert not any(div(n, graph, nums))
    assert all(z <= c*den for z, (_, _, c) in zip(nums, graph))
    def score(v):
        return v[-1] - penalty*sum(max(0, -z) for z in v)
    start, scale = score(nums), den
    while den > 1:
        adj = [[] for _ in range(n)]
        for i, (u, v, _) in enumerate(graph):
            if nums[i] % 2:
                adj[u].append(i)
                adj[v].append(i)
        delta = [0] * len(graph)
        for root in range(n):
            v = root
            while adj[v]:
                i = adj[v].pop()
                if delta[i]:
                    continue
                a, b, _ = graph[i]
                delta[i] = 1 if a == v else -1
                v = b if a == v else a
            assert v == root
        plus = [(z+d)//2 for z, d in zip(nums, delta)]
        minus = [(z-d)//2 for z, d in zip(nums, delta)]
        assert score(plus)+score(minus) == score(nums)
        nums = max((plus, minus), key=score)
        den //= 2
    assert not any(div(n, graph, nums))
    assert score(nums)*scale >= start
    assert all(f <= c for f, (_, _, c) in zip(nums, graph))
    return nums


def recover(n, graph, H, B, proposed):
    """Check only consequences of J <= -m/12. Invalid proposals return None."""
    if proposed is None:
        return None
    K = graph[-1][2]
    if not (len(proposed) == len(graph) and
            all(isinstance(f, (int, Q)) for f in proposed)):
        return None
    den = max(f.denominator for f in proposed)
    if (any(f.denominator & (f.denominator-1) for f in proposed) or
            6*proposed[-1] < H or
            any(not -Q(1, 16*K*K) <= f <= c
                for f, (_, _, c) in zip(proposed, graph))):
        return None
    nums = [int(f*den) for f in proposed]
    if any(div(n, graph, nums)):
        return None
    a = round_circulation(n, graph, nums, den, K)
    assert min(a) >= 0 and 8*a[-1] >= H
    limits = [(u, v, (c*B+K-1)//K) for u, v, c in graph]
    z = round_circulation(n, limits, [f*B for f in a], K, 0)
    assert min(z) >= 0 and 8*K*z[-1] >= B*H
    return z


def solve(n, edges, oracle, ratio=32):
    """No value advice. A failed heuristic never certifies a cut."""
    assert n >= 2 and ratio >= 1
    assert all(0 <= u < n and 0 <= v < n and c >= 0 and type(c) is int
               for u, v, c in edges)
    f = [0]*len(edges)
    stats = Counter()
    upper = sum(c for u, v, c in edges if u == 0 and v != 0)
    B = 1 << max(0, (upper-1).bit_length())
    while B:
        res = residual(edges, f)
        graph, refs, K = normalize(n, res, B)
        H = (K+ratio-1)//ratio
        trial = oracle(n, graph, H)
        stats['calls'] += 1
        z = recover(n, graph, H, B, trial)
        if z is None:
            stats['misses'] += 1
            B //= 2
            continue
        for (i, sign), a in zip(refs, z):
            f[i] += sign*a
            stats['reverse_used'] += int(sign < 0 and a > 0)
        stats['steps'] += 1
        if stats['steps'] > 16*ratio*(upper.bit_length()+1):
            return None, stats
    side = reachable(n, edges, f)
    if n-1 in side:
        return None, stats
    value = check(n, edges, f)
    assert value == sum(c for u, v, c in edges if u in side and v not in side)
    return (value, f, side), stats


def order(n, edges):
    """Topological on DAGs after ignoring arcs into s or out of t. BFS otherwise."""
    out = [[] for _ in range(n)]
    deg = [0]*n
    for u, v, c in edges:
        if v and u != n-1 and u != v and c:
            out[u].append(v)
            deg[v] += 1
    todo = [u for u in range(n-1) if not deg[u]]
    for u in todo:
        for v in out[u]:
            deg[v] -= 1
            if not deg[v] and v != n-1:
                todo.append(v)
    if len(todo) < n-1:
        todo, seen = [0], {0, n-1}
        for u in todo:
            for v in out[u]:
                if v not in seen:
                    seen.add(v)
                    todo.append(v)
        todo.extend(v for v in range(n) if v not in seen)
    return todo + [n-1]


def sweep(n, edges, vertices, reverse=False, tighten=True):
    """One integer capacity split and one backward deletion, on a fixed order."""
    seq = vertices[::-1] if reverse else vertices
    rank = {v:i for i,v in enumerate(seq)}
    out = [[] for _ in range(n)]
    inc = [[] for _ in range(n)]
    cap = [0]*len(edges)
    for i, (u, v, c) in enumerate(edges):
        if reverse:
            u, v = v, u
        if rank[u] < rank[v]:
            cap[i] = c
            out[u].append(i)
            inc[v].append(i)
    if tighten:
        for path, enter, leave in ((seq, inc, out), (seq[::-1], out, inc)):
            for v in path[1:-1]:
                bound = sum(cap[i] for i in enter[v])
                for i in leave[v]:
                    cap[i] = min(cap[i], bound)
    x = cap.copy()
    for v in seq[1:-1]:
        supply = sum(x[i] for i in inc[v])
        total = sum(cap[i] for i in out[v])
        if supply < total:
            for i in out[v]:
                x[i] = supply*cap[i]//total
    for v in seq[-2:0:-1]:
        demand = sum(x[i] for i in out[v])
        for i in inc[v]:
            x[i] = min(demand, x[i])
            demand -= x[i]
        assert demand == 0
    return x, cap


def pack(n, graph, x):
    """Attach the return edge, trimming an oversupply on acyclic support."""
    edges = graph[:-1]
    value = check(n,edges,x)
    K = graph[-1][2]
    if value <= K:
        return x+[value]
    support = [(u,v,a) for (u,v,_),a in zip(edges,x)]
    rows = [[] for _ in range(n)]
    for i,(u,v,c) in enumerate(support):
        if c:
            rows[u].append((i,v,c))
    f = [0]*len(x)
    supply = [K]+[0]*(n-1)
    for u in order(n,support)[:-1]:
        for i,v,c in rows[u]:
            f[i] = min(c,supply[u])
            supply[u] -= f[i]
            supply[v] += f[i]
        assert supply[u] == 0
    assert check(n,edges,f) == K
    return f+[K]


def split_oracle(n, graph, H):
    edges = graph[:-1]
    vertices = order(n, edges)
    best = None
    for rev in (False, True):
        f, _ = sweep(n, edges, vertices, rev)
        val = check(n, edges, f)
        if val >= H and (best is None or val > best[-1]):
            best = pack(n,graph,f)
    return best


def reference(n, graph, H):
    """Slow positive control. Unit of work is a BFS augment, not a sweep."""
    edges = graph[:-1]
    f = [0]*len(edges)
    value = 0
    while value < H:
        adj = [[] for _ in range(n)]
        for u, v, c, i, sign in residual(edges, f):
            adj[u].append((v, c, i, sign))
        prev = {0: None}
        todo = deque([0])
        while todo and n-1 not in prev:
            u = todo.popleft()
            for v, c, i, sign in adj[u]:
                if v not in prev:
                    prev[v] = u, c, i, sign
                    todo.append(v)
        if n-1 not in prev:
            return None
        v, delta = n-1, H-value
        while v:
            v, c, _, _ = prev[v]
            delta = min(delta, c)
        v = n-1
        while v:
            v, _, i, sign = prev[v]
            f[i] += sign*delta
        value += delta
    return f+[value]
