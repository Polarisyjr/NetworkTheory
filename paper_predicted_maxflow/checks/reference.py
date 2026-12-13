"""M51 dual-length blocking, with an optional M52 interpolation search."""
from collections import deque
from dataclasses import dataclass

from blocking import block, maximal_circulation
from deficit import div


@dataclass
class Result:
    status: str  # flow, cut, separator
    flow: list
    value: int
    phases: list
    label: list
    sign: list
    paid: int


def distances(n, edges, s):
    adj = [[] for _ in range(n)]
    for a, b, _, length, _, _ in edges:
        adj[a].append((b, length))
    queue = deque([s])
    d = [n] * n
    d[s] = 0
    done = [False] * n
    while queue:
        a = queue.popleft()
        if done[a]:
            continue
        done[a] = True
        for b, length in adj[a]:
            if d[b] > d[a] + length:
                d[b] = d[a] + length
                if length:
                    queue.append(b)
                else:
                    queue.appendleft(b)
    return d


def solve(n, arcs, s, t, K, h, *, budget=None, witness=None, prefill=False):
    """Run until K/2, a cut, or the next distance exceeds budget.
    The witness is optional test data and only used in assertions.
    """
    assert s != t and K > 0 and K % 2 == 0 and len(arcs) == len(h)
    boxes = []
    for (a, b, u), z in zip(arcs, h):
        assert 0 <= z <= u and isinstance(z, int)
        boxes.extend([(a, b, z), (a, b, u-z)])
    if witness is not None:
        assert len(witness) == len(h)
        assert all(0 <= z <= u for (_, _, u), z in zip(arcs, witness))
        assert div(n, arcs, witness) == [2*K*((v == s)-(v == t)) for v in range(n)]
    x = [0] * len(boxes)
    if prefill:
        x[::2] = maximal_circulation(n,boxes[::2])
    F, log = 0, []
    while True:
        flow = [x[i] + x[i+1] for i in range(0, len(x), 2)]
        W = sum(x[1::2])
        assert div(n, arcs, flow) == [F*((v == s)-(v == t)) for v in range(n)]
        if F == K//2:
            return Result('flow', flow, F, log, [], [], W)
        edges = []
        for i, ((a, b, u), z) in enumerate(zip(boxes, x)):
            assert 0 <= z <= u
            if z < u:
                edges.append((a, b, u-z, i % 2, i, 1))
            if z:
                edges.append((b, a, z, 1, i, -1))
        raw = distances(n, edges, s)
        d = raw[t]
        if d == n:
            assert witness is None
            assert F == sum(u for a, b, u in arcs if raw[a] < n and raw[b] == n)
            return Result('cut', flow, F, log, raw, [], W)
        assert not log or log[-1]['d'] < d
        assert W <= d*F
        label = [min(d, z) for z in raw]
        sign = [(label[b] > label[a]) - (label[b] < label[a]) for a, b, _ in arcs]
        if witness is not None:
            gap = sum(q*(g-z) for q, g, z in zip(sign, witness, h))
            assert gap >= d*(2*K-F) - W >= d*K
        if budget is not None and d > budget:
            return Result('separator', flow, F, log, label, sign, W)
        # Use actual distances for the tight graph. Unreachable vertices
        # and vertices beyond the sink label need not be included.
        tight = [e for e in edges if raw[e[0]] + e[3] == raw[e[1]] <= d]
        stats = dict(d=d, tight=len(tight))
        q, change = block(n, [e[:3] for e in tight], s, t, K//2-F, stats)
        assert q >= 0 and sum(e[3]*z for e, z in zip(tight, change)) == d*q
        stats.update(q=q, undo=sum(z for e, z in zip(tight, change) if e[5] < 0))
        for e, z in zip(tight, change):
            x[e[4]] += e[5] * z
        F += q
        assert sum(x[1::2]) <= W + d*q
        log.append(stats)


def interpolate(n, arcs, s, t, K, low, high, budget, *, witness=None):
    """Search the segment low..high. 'separator' is NOT an infeasibility verdict."""
    assert 2*len(arcs) < K and budget >= 0
    assert len(low) == len(high) == len(arcs)
    assert all(0 <= l <= u and 0 <= h <= u
               for l, h, (_, _, u) in zip(low, high, arcs))
    delta = [h-l for l, h in zip(low, high)]
    width = sum(map(abs, delta))
    idx, den, history = 0, 1, []
    while True:
        mid = 2*idx + 1
        h = [z + mid*r//(2*den) for z, r in zip(low, delta)]
        res = solve(n, arcs, s, t, K, h, budget=budget, witness=witness)
        history.append((mid, 2*den, res.status, len(res.phases)))
        if res.status != 'separator':
            return res, history
        slope = sum(q*z for q, z in zip(res.sign, delta))
        if slope == 0 or width <= den*K:
            return res, history
        idx = 2*idx + (slope > 0)
        den *= 2


def bfs_budget(n, arcs, s, t):
    """Static two-sided BFS heuristic. No worst-case phase claim."""
    ds = distances(n, [(a,b,u,1,0,0) for a,b,u in arcs if u], s)
    dt = distances(n, [(b,a,u,1,0,0) for a,b,u in arcs if u], t)
    return [u if a == s or b == t or
            (ds[b] == ds[a]+1 and dt[a] == dt[b]+1 and ds[b] < n and dt[a] < n)
            else 0 for a,b,u in arcs]


def scaled_budget(n, arcs, s, t):
    """Classify each arc at the dyadic threshold of its own capacity."""
    h = [0] * len(arcs)
    for k in sorted({u.bit_length()-1 for _,_,u in arcs if u}):
        cutoff = 1 << k
        filtered = [(a,b,u if u >= cutoff else 0) for a,b,u in arcs]
        probe = bfs_budget(n, filtered, s, t)
        for i, (_,_,u) in enumerate(arcs):
            if cutoff <= u < 2*cutoff:
                h[i] = probe[i]
    return h


def share_budget(n, arcs, s, t):
    """Local proxy only. Score shares affect BFS, never actual capacities."""
    inc, out = [0]*n, [0]*n
    for a,b,u in arcs:
        inc[b] += u
        out[a] += u
    scores = []
    for a,b,u in arcs:
        score = u
        if u and a != s:
            score = min(score, 2*u*inc[a]//out[a])
        if u and b != t:
            score = min(score, 2*u*out[b]//inc[b])
        scores.append((a,b,score))
    mask = scaled_budget(n, scores, s, t)
    return [u if bit else 0 for (_,_,u), bit in zip(arcs,mask)]


def oracle(n, arcs, s, t, K, rho):
    """Uncapped full run for M49. General phase bound is linear in n."""
    assert rho >= 2
    res = solve(n, arcs, s, t, K, share_budget(n, arcs, s, t))
    return res.flow if res.status == 'flow' else None
