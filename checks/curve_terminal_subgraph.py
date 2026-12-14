"""Replay one scale with exact components and low diagnostic saturation thresholds."""
from collections import Counter
from heapq import heappop, heappush
from random import Random

V = set(range(25))
edges = {}
stats = Counter()
P = 7
DEPTH = 3*P+4


def ends(ids):
    return {x for e in ids for x in edges[e][:2]}


def graph(ids):
    g = {u: [] for u in V}
    for e in sorted(ids):
        x, y, w = edges[e]
        g[x].append((y, w, e))
        g[y].append((x, w, e))
    return g


def distances(g, root):
    d, prev, q = {root: 0}, {}, [(0, root)]
    while q:
        a, x = heappop(q)
        if a != d[x]:
            continue
        for y, w, e in g[x]:
            if a+w < d.get(y, 10**9):
                d[y] = a+w
                prev[y] = x, e
                heappush(q, (a+w, y))
    return d, prev


def path(prev, x, y):
    seq = []
    while y != x:
        y, e = prev[y]
        seq.append(e)
    return seq[::-1]


def demands(g, terminals):
    todo, req = set(terminals), set()
    while todo:
        d, _ = distances(g, min(todo))
        group = sorted(todo.intersection(d))
        todo -= d.keys()
        k = (len(group)-1).bit_length()
        for mask in range(1 << k):
            for j in range(k):
                x, y = group[mask % len(group)], group[(mask ^ (1 << j)) % len(group)]
                if x != y:
                    req.add((min(x, y), max(x, y)))
    return req


class Layer:
    def __init__(self):
        self.z, self.t, self.count, self.routes = set(), set(), Counter(), {}
        self.last = None

    def repair(self, live, terminal, retained, cap):
        self.t |= terminal
        while True:
            self.t |= ends(self.z)
            allowed = live - self.z
            if self.last is not None:
                assert allowed <= self.last
            self.last = allowed
            g = graph(allowed)
            need = demands(g, self.t)
            old = self.routes
            self.routes = {k: seq for k, seq in old.items() if k in need and set(seq) <= live}
            stats['broken'] += sum(k in need and not set(seq) <= live for k, seq in old.items())
            missing = need - self.routes.keys()
            if not missing:
                break
            x, y = min(missing)
            seq = path(distances(g, x)[1], x, y)
            self.routes[x, y] = seq
            retained.update(seq)
            for e in seq:
                self.count[e] += 1
                assert self.count[e] <= cap
                if self.count[e] == cap:
                    self.z.add(e)
                    stats['saturations'] += 1
        retained.update(self.z & live)
        stats['old_masked'] += sum(bool(self.z.intersection(seq)) for seq in self.routes.values())

    def connect(self, x, y):
        if x == y:
            return []
        g = {x: [] for x in self.t}
        for (u, v), seq in self.routes.items():
            g[u].append((v, 1, (u, v)))
            g[v].append((u, 1, (u, v)))
        cur, result = x, []
        for u, v in path(distances(g, x)[1], x, y):
            result.extend(self.routes[u, v][::1 if u == cur else -1])
            cur = v if cur == u else u
        assert cur == y
        return result


def check(layers, i, x, y, seq):
    if not seq:
        assert x == y
        return []
    a = layers[i]
    assert x in a.t and y in a.t
    hits = [j for j, e in enumerate(seq) if e in a.z]
    stats['max_level'] = max(stats['max_level'], i)
    if not hits:
        return a.connect(x, y)
    pos = [x]
    for e in seq:
        u, v, _ = edges[e]
        pos.append(u if v == pos[-1] else v)
    l, r = hits[0], hits[-1]
    first, last = a.connect(x, pos[l]), a.connect(pos[r+1], y)
    if l == r:
        stats['single'] += 1
        return first+[seq[l]]+last
    stats['middle'] += 1
    mid = check(layers, i+1, pos[l+1], pos[r], seq[l+1:r])
    return first+[seq[l]]+mid+[seq[r]]+last


def run(seed, cap):
    rng = Random(seed)
    pairs = [(x, x+j) for x in V for j in (1, 5) if x+j in V and (j == 5 or x%5 != 4)]
    slots = {}

    def add(k):
        e = len(edges)
        edges[e] = (*k, rng.randint(1, 8))
        slots[k] = e
        return e

    for pair in pairs:
        if rng.random() < .82:
            add(pair)
    terminals = set(rng.sample(sorted(V), 10))
    for step in range(52):
        if step == 0 or step == limit:
            tick = 0
            limit = step+max(1, len(terminals)//2)
            layers, ever, retained = {}, set(), set()
            stats['epochs'] += 1
        inserted = None
        action = rng.randrange(4)
        if step and action == 0 and V-terminals:
            terminals.add(rng.choice(sorted(V-terminals)))
        elif step and action == 1 and len(terminals) > 4:
            terminals.remove(rng.choice(sorted(terminals)))
        elif step and action == 2 and len(slots) != len(pairs):
            inserted = add(rng.choice([k for k in pairs if k not in slots]))
        elif step:
            use = Counter(e for a in layers.values() for seq in a.routes.values() for e in seq)
            pair = max(slots, key=lambda k: (use[slots[k]], rng.random()))
            retained.discard(slots.pop(pair))
        live = set(slots.values())
        ever |= terminals
        for i in range(DEPTH+1):
            if tick % (1 << max(P-i, 0)) == 0:
                layers[i] = Layer()
            elif inserted is not None:
                layers[i].z.add(inserted)
            layer = layers[i]
            layer.repair(live, ever if i == 0 else ends(layers[i-1].z), retained, cap)
        assert retained <= live
        if layers[DEPTH].z:
            return False
        g = graph(live)
        for x in sorted(terminals):
            d, prev = distances(g, x)
            for y in sorted(terminals & d.keys()):
                if x >= y:
                    continue
                seq = check(layers, 0, x, y, path(prev, x, y))
                cur, length = x, 0
                for e in seq:
                    assert e in retained
                    u, v, w = edges[e]
                    assert cur in (u, v)
                    cur = u if cur == v else v
                    length += w
                assert cur == y and length >= d[y]
                stats['pairs'] += 1
        tick += 1
        stats['snapshots'] += 1
    return True


if __name__ == '__main__':
    for seed in range(12):
        assert run(seed, 16)
    assert all(stats[k] for k in ('saturations','single','middle','old_masked','max_level','broken'))
    print('exact component model, 5x5 weighted grids, threshold 16')
    for k in sorted(stats):
        print(k, stats[k])
    stats.clear()
    fails = [seed for seed in range(12) if not run(seed, 12)]
    assert fails
    print('threshold 12: last layer nonempty for seeds', fails)
    assert not run(0, 1)
    print('threshold 1: last layer nonempty, as expected')
