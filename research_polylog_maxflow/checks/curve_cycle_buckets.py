"""Check conditioned edge loads exactly in floating point and expand sampled walks."""
from random import Random
import numpy as np

rng = Random(783021)
B, copies, t = 3, 7, 6
peak = 0
max_load = 0
min_success = 1
calls = 0


def flip(w):
    return [-i for i in reversed(w)]


def verify(g, u, v, w):
    for j in w:
        a, b = g[abs(j)]
        if j < 0:
            a, b = b, a
        assert u == a
        u = b
    assert u == v


def route(n, g, pairs, levels):
    global peak, max_load, calls, min_success
    calls += 1
    adj = [[] for _ in range(n)]
    for j, (a, b) in g.items():
        adj[a].append(j)
        adj[b].append(-j)
    deg = [len(q) for q in adj]
    assert min(deg) > 0
    if levels == 0:
        # Exact breadth-first search in the final small virtual graph.
        ans = []
        for a, b in pairs:
            paths = {a: []}
            queue = [a]
            for x in queue:
                for j in adj[x]:
                    y = g[abs(j)][int(j > 0)]
                    if y not in paths:
                        paths[y] = paths[x]+[j]
                        queue.append(y)
            ans.append(paths[b])
        return ans

    d = np.array(deg, dtype=float)
    p = np.eye(n)/2
    for a, b in g.values():
        p[a, b] += .5/d[a]
        p[b, a] += .5/d[b]
    powers = [np.eye(n)]
    while np.min(powers[-1]/(d/d.sum())) < .5 or np.max(powers[-1]/(d/d.sum())) > 2:
        powers.append(powers[-1] @ p)
        assert len(powers) < 500
    mix = max(t, len(powers)-1)
    steps = 2*mix+1
    while len(powers) <= steps:
        powers.append(powers[-1] @ p)
    cells = [list(range(k, n, B)) for k in range(B)]
    accept = np.zeros((n, B))
    for k, cell in enumerate(cells):
        accept[cell, k] = d.min()/d[cell]
    prob = powers[-1] @ accept
    min_success = min(min_success, prob.min())
    assert np.all(prob >= .5*d.min()*np.array(list(map(len, cells)))/d.sum()-1e-12)
    # For each directed edge at each time, sum exact expectations over
    # sources, and independently evaluate the bucket reversibility bound.
    i = np.arange(n)
    z = accept > 0
    for s in range(steps):
        future = powers[steps-s-1]
        q = (future @ accept)[:, i % B] / prob[i, i % B]
        load = (powers[s].T @ q.T)*copies/(2*d[:, None])
        upper = ((powers[s] @ z) @ (future @ z).T)*copies/(2*d.min()*prob.min())
        assert np.all(load <= upper + 1e-10)
        for a, b in g.values():
            max_load = max(max_load, load[a, b], load[b, a])

    def leg(x, cell):
        for _ in range(10000):
            w, y = [], x
            for _ in range(steps):
                if rng.getrandbits(1):
                    j = rng.choice(adj[y])
                    y = g[abs(j)][int(j > 0)]
                    w.append(j)
            if y % B == cell and rng.randrange(deg[y]) < min(deg):
                return y//B, w
        raise RuntimeError("too many rejected trials")

    buckets = [[] for _ in cells]
    for j, (a, b) in enumerate(pairs):
        buckets[rng.randrange(B)].append((j, a, b))
    ans = [None]*len(pairs)
    for k, cell in enumerate(cells):
        child, lift, requests, legs = {}, {}, [], []
        for x in cell:
            for _ in range(copies):
                y, w = leg(x, k)
                j = len(child)+1
                child[j] = (x//B, y)
                lift[j] = w
        for index, a, b in buckets[k]:
            u, left = leg(a, k)
            v, right = leg(b, k)
            requests.append((u, v))
            legs.append((index, left, right))
        inner = route(len(cell), child, requests, levels-1)
        for (index, left, right), w in zip(legs, inner):
            out = left.copy()
            for j in w:
                out.extend(lift[j] if j > 0 else flip(lift[-j]))
            out.extend(flip(right))
            ans[index] = out
    for (a, b), w in zip(pairs, ans):
        verify(g, a, b, w)
        peak = max(peak, len(w))
    return ans


for n in (39, 83, 112):
    g = {}
    for i in range(n):
        for j in [(i+1) % n, rng.randrange(n), rng.randrange(n), rng.randrange(n)]:
            g[len(g)+1] = (i, j)
    pairs = [(rng.randrange(n), rng.randrange(n)) for _ in range(120)]
    route(n, g, pairs, 3)
print("recursive calls", calls, "top-level requests", 360, "maximum expanded steps", peak)
print("minimum acceptance %.6f, maximum expected directed load per step %.6f" %
      (min_success, max_load))
print("conditioned-load inequalities and all expanded endpoints passed")
