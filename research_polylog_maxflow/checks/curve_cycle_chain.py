"""Exact integer checks for lifting, disjoint compression and online scores."""
from collections import defaultdict, deque
from fractions import Fraction
from heapq import heappop, heappush
from random import Random

rng = Random(20261214)


def rev(w):
    return [-i for i in reversed(w)]


def ends(g, i):
    a, b, _ = g[abs(i)]
    return (a, b) if i > 0 else (b, a)


def length(g, w):
    return sum(g[abs(i)][2] for i in w)


def gain(y, w):
    return sum(y.get(abs(i), 0) * (1 if i > 0 else -1) for i in w)


def check(g, w, u, v):
    for i in w:
        a, b = ends(g, i)
        assert a == u
        u = b
    assert u == v


def add(f, w, x):
    for i in w:
        f[abs(i)] += x if i > 0 else -x


def norm(g, f):
    bal = defaultdict(int)
    for i, (u, v, _) in g.items():
        bal[u] += f[i]
        bal[v] -= f[i]
    assert not any(bal.values())
    return sum(abs(f[i]) * g[i][2] for i in g)


def grid(n):
    g = {}
    for v in range(n**3):
        for r in (1, n, n*n):
            if v // r % n < n-1 and rng.random() > .21:
                g[len(g)+1] = (v, v+r, 1 << rng.randrange(7))
    return g


def adjacency(g, keep):
    adj = defaultdict(list)
    for i in sorted(keep):
        u, v, _ = g[i]
        adj[u].append(i)
        adj[v].append(-i)
    return adj


def shortest(adj, g, u, v):
    queue = [(0, u, [])]
    seen = set()
    while queue:
        d, x, w = heappop(queue)
        if x in seen:
            continue
        seen.add(x)
        if x == v:
            return w
        for i in adj[x]:
            heappush(queue, (d+g[abs(i)][2], ends(g, i)[1], w+[i]))
    return None


def forest(g, size):
    nodes = {v for a, b, _ in g.values() for v in (a, b)}
    root = {v: v for v in nodes}
    cells = {v: [v] for v in nodes}
    keep = set()
    for i in sorted(g, key=lambda i: g[i][2] * rng.uniform(.3, 2)):
        u, v, _ = g[i]
        a, b = root[u], root[v]
        if a != b and len(cells[a])+len(cells[b]) <= size:
            for x in cells[b]:
                root[x] = a
            cells[a].extend(cells.pop(b))
            keep.add(i)
    return root, keep


def compress(g, keep):
    adj = adjacency(g, keep)
    rem = set(keep)
    q = deque(v for v in adj if len(adj[v]) == 1)
    while q:
        v = q.popleft()
        if len(adj[v]) == 1:
            i = adj[v].pop()
            rem.remove(abs(i))
            b = ends(g, i)[1]
            adj[b].remove(-i)
            if len(adj[b]) == 1:
                q.append(b)
    child, parts, cycles = {}, {}, []
    for a in sorted(adj, key=lambda v: len(adj[v]) == 2):
        for i in adj[a]:
            if abs(i) not in rem:
                continue
            w = []
            while True:
                w.append(i)
                rem.remove(abs(i))
                b = ends(g, i)[1]
                if b == a or len(adj[b]) != 2:
                    break
                i = next(j for j in adj[b] if j != -i)
            check(g, w, a, b)
            if a == b:
                cycles.append(w)
            else:
                j = len(child)+1
                child[j] = a, b, length(g, w)
                parts[j] = w
    assert not rem
    return child, parts, cycles


def build(g, f, size):
    # Small examples use a greedy spanner with exact shortest-path searches.
    root, tree = forest(g, size)
    adj = adjacency(g, tree)
    arm = {u: shortest(adj, g, u, r) for u, r in root.items()}
    proj, lift = {}, {}
    for i, (a, b, _) in g.items():
        if root[a] != root[b]:
            lift[i] = rev(arm[a])+[i]+arm[b]
            proj[i] = root[a], root[b], length(g, lift[i])
    sub, paths = set(), {}
    for i in sorted(proj, key=lambda j: proj[j][2]):
        u, v, l = proj[i]
        w = shortest(adjacency(proj, sub), proj, u, v)
        if w is None or length(proj, w) > 1.35*l:
            sub.add(i)
        else:
            paths[i] = w
    records, coeff = [], []
    residual = defaultdict(int)
    for i, (a, b, _) in g.items():
        if i in tree or i in sub:
            w = [i]
        elif i not in proj:
            w = shortest(adj, g, a, b)
        else:
            w = arm[a].copy()
            for j in paths[i]:
                w += lift[j] if j > 0 else rev(lift[-j])
            w += rev(arm[b])
        check(g, w, a, b)
        add(residual, w, f[i])
        if w != [i]:
            records.append([i]+rev(w))
            coeff.append(f[i])
    child, parts, cycles = compress(g, tree | sub)
    for w in cycles:
        records.append(w)
        coeff.append(gain(residual, w[:1]))
    fc = defaultdict(int)
    rebuild = defaultdict(int)
    owners = {}
    for j, w in parts.items():
        fc[j] = gain(residual, w[:1])
        add(rebuild, w, fc[j])
        for i in w:
            assert abs(i) not in owners
            owners[abs(i)] = j, (1 if i > 0 else -1)
    assert norm(child, fc) + sum(abs(gain(residual, w[:1]))*length(g, w)
                                for w in cycles) == norm(g, residual)
    index = defaultdict(list)
    for j, (w, x) in enumerate(zip(records, coeff)):
        check(g, w, ends(g, w[0])[0], ends(g, w[0])[0])
        add(rebuild, w, x)
        for i in w:
            index[abs(i)].append((j, 1 if i > 0 else -1))
    assert all(f[i] == rebuild[i] for i in g)
    return (g, records, coeff, index, owners, parts, [0]*len(records)), child, fc


def one(n):
    g = grid(n)
    f = defaultdict(int)
    _, tree = forest(g, 10**9)
    adj = adjacency(g, tree)
    for i, (a, b, _) in g.items():
        if i not in tree:
            add(f, [i]+shortest(adj, g, b, a), rng.randint(-6, 6))
    cost = norm(g, f)
    layers = []
    cur, flow = g, f
    for cap in (3, 3, 4, 10**9):
        if not cur:
            break
        layer, cur, flow = build(cur, flow, cap)
        layers.append(layer)
    assert not cur
    total = sum(abs(x)*length(h, w) for h, rec, co, *_ in layers
                for w, x in zip(rec, co))
    assert total >= cost > 0
    y = defaultdict(int)
    high = 0
    for _ in range(75):
        i = rng.choice(list(g))
        delta = rng.randint(-200, 200)
        y[i] += delta
        cur = y
        score = 0
        best = Fraction(0)
        touched = 0
        for h, rec, co, index, owners, parts, vals in layers:
            if i is not None:
                for j, sign in index[i]:
                    vals[j] += sign*delta
                    touched += 1
                i, sign = owners.get(i, (None, 0))
                delta *= sign
            for j, w in enumerate(rec):
                assert vals[j] == gain(cur, w)
                score += vals[j]*co[j]
                best = max(best, Fraction(abs(vals[j]), length(h, w)))
            cur = {j: gain(cur, w) for j, w in parts.items()}
        assert score == sum(f[i]*y[i] for i in g)
        assert abs(score) <= best*total
        high = max(high, touched)
    return len(g), len(layers), total/cost, high


if __name__ == '__main__':
    for side in (4, 5, 6):
        rows = [one(side) for _ in range(12)]
        print("side", side, "trials", len(rows), "updates", len(rows)*75,
              "max edges", max(r[0] for r in rows), "max layers", max(r[1] for r in rows),
              "max cost ratio %.6f" % max(r[2] for r in rows),
              "max occurrences touched", max(r[3] for r in rows))
    print("exact reconstruction, compression length, single owner and gradient checks passed")
