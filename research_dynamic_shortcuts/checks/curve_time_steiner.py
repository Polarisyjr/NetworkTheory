"""Replay two clocks, persistent representatives and fixed shortcuts on weighted grids."""
from collections import Counter, defaultdict
from heapq import heappop, heappush
from random import Random

V = set(range(16))
P = 5
RADIUS = 11
stats = Counter()
ends, weight = {}, {}


def adj(nodes, edges):
    g = {x: [] for x in nodes}
    for e in edges:
        x, y = ends[e]
        if x in nodes and y in nodes:
            g[x].append((y, e))
            g[y].append((x, e))
    return g


def search(g, x):
    dist, par = {x: 0}, {}
    q = [(0, x)]
    while q:
        d, u = heappop(q)
        if d != dist[u]:
            continue
        for v, e in g[u]:
            alt = d + weight[e]
            if alt < dist.get(v, 10**9):
                dist[v], par[v] = alt, (u, e)
                heappush(q, (alt, v))
    return dist, par


def walk(par, x, y):
    a = []
    while y != x:
        y, e = par[y]
        a.append(e)
    return tuple(reversed(a))


def pieces(g):
    rest = set(g)
    while rest:
        part = set(search(g, min(rest))[0])
        rest -= part
        yield part


def halving(seq):
    if seq:
        yield seq
        if len(seq) > 1:
            mid = len(seq)//2
            yield from halving(seq[:mid])
            yield from halving(seq[mid:])


class Tree:
    def __init__(self, name, nodes, edges, inputs):
        self.name = name
        root = min(inputs)
        _, par = search(adj(nodes, edges), root)
        self.active = set(inputs)
        self.edges = set().union(*(walk(par, root, x) for x in inputs))
        self.nodes = set(inputs).union(*(ends[e] for e in self.edges))
        self.reps = {root}
        self.cuts = 0
        # Suppress unary nonterminals, then split each heavy chain.
        g = adj(self.nodes, self.edges)
        keep = inputs | {x for x in g if len(g[x]) > 2}
        children = defaultdict(list)
        for x in keep - {root}:
            y, path = x, []
            while True:
                y, e = par[y]
                path.append(e)
                if y in keep:
                    break
            children[y].append((x, tuple(reversed(path))))

        def size(x):
            return 1 + sum(size(y) for y, _ in children[x])

        self.ids = set()

        def build(x, chain):
            out = sorted(children[x], key=lambda item: -size(item[0]))
            if not out:
                for group in halving(chain):
                    self.ids.add(sum(group, ()))
                return
            y, path = out[0]
            build(y, chain + [path])
            for y, path in out[1:]:
                self.ids.add(path)
                build(y, [])

        build(root, [])
        assert len(self.ids) <= 4*len(inputs)
        stats['shortcut_births'] += len(self.ids)
        stats['input_charge'] += len(inputs) if len(inputs) > 1 else 0

    def step(self, deleted, staying):
        self.active &= staying
        if deleted in self.edges:
            self.edges.remove(deleted)
            self.ids = {seq for seq in self.ids if deleted not in seq}
            self.cuts += 1
            stats['cuts'] += 1
            stats['later_cuts'] += self.cuts > 1
        g = adj(self.nodes, self.edges)
        new, routes = set(), {}
        for comp in pieces(g):
            group = self.active & comp
            if not group:
                continue
            old = self.reps & group
            assert len(old) <= 1
            rep = min(old or group)
            new.add(rep)
            _, par = search(g, rep)
            for x in group:
                seq = walk(par, rep, x)
                # Check exact tree path by concatenating intact interval IDs.
                dp = [0] + [999]*len(seq)
                for j in range(1, len(dp)):
                    for i in range(j):
                        if seq[i:j] in self.ids or seq[i:j][::-1] in self.ids:
                            dp[j] = min(dp[j], dp[i]+1)
                assert dp[-1] <= 4*(P+1)**2
                routes[x] = (rep, dp[-1], sum(weight[e] for e in seq))
        self.reps = new
        return routes


class Layer:
    def __init__(self, blocks, edges, inputs, parent):
        self.initial = self.last = set(inputs)
        self.forest = []
        nontrivial = 0
        for b, nodes in blocks.items():
            group = {x for c, x in inputs if c == b}
            if group:
                self.forest.append(Tree(b, nodes, edges, group))
                if len(group) >= 2:
                    nontrivial += len(group)
        if parent:
            assert nontrivial <= 2*len(inputs - parent.start)
            assert len(inputs - parent.start) <= (P+2)*(parent.changes + parent.losses)
        self.start = self.out = None
        self.changes = self.losses = 0

    def step(self, inputs, deleted, changes):
        self.changes += changes
        self.losses += deleted is not None
        routes = {}
        cuts = 0
        for tree in self.forest:
            b = tree.name
            cuts += deleted in tree.edges
            for x, result in tree.step(deleted, {x for c, x in inputs if c == b}).items():
                routes[b, x] = result
        assert cuts <= 1
        for b, x in inputs - set(routes):
            routes[b, x] = (x, 0, 0)
        out = {(b, routes[b, x][0]) for b, x in inputs}
        if self.out is None:
            self.start = out
        else:
            assert len(out - self.out) <= len(inputs ^ self.last) + cuts
            assert len(self.out - out) <= len(self.last - inputs)
            stats['output_withdrawals'] += len(self.out - out)
        self.out, self.last = out, set(inputs)
        return routes


class Epoch:
    def __init__(self, live, terminals, birth, height, stress):
        self.edges = set(live)
        self.birth, self.height, self.stress = birth, height, stress
        self.terminals = set(terminals)
        self.blocks, self.next = {0: V}, 1
        self.layers, self.old = {}, set()

    def step(self, t, inserted, deleted):
        self.edges.discard(deleted)
        if inserted is not None and t > self.birth:
            self.terminals.update(ends[inserted])
        blocks = {}
        for b, nodes in self.blocks.items():
            parts = list(pieces(adj(nodes, self.edges)))
            if self.stress and (t-self.birth) in (3, 7, 13):
                # Force extra splits independently of diameter, for accounting only.
                halves = []
                for part in parts:
                    a = set(sorted(part)[:len(part)//2])
                    for side in (a, part-a):
                        halves.extend(pieces(adj(side, self.edges)))
                parts = halves
            parts.sort(key=len, reverse=True)
            blocks[b] = parts[0]
            for part in parts[1:]:
                blocks[self.next] = part
                self.next += 1
        self.blocks = blocks
        current = {(b, x) for b, nodes in blocks.items() for x in nodes & self.terminals}
        count = len(self.old ^ current)
        stats['moves'] += len(self.old-current)
        self.old = current
        self.route = {x: (b, x, 0, 0) for b, x in current}
        parent = None
        for h in reversed(range(self.height+1)):
            fresh = t % (1 << h) == 0
            if fresh:
                self.layers[h] = Layer(blocks, self.edges, current, parent)
            layer = self.layers[h]
            rows = layer.step(current, None if fresh else deleted, 0 if fresh else count)
            for x, (b, v, hops, length) in self.route.items():
                y, j, d = rows[b, v]
                self.route[x] = b, y, hops+j, length+d
            current, parent = layer.out, layer
        assert len(current) == len({b for b, x in current})
        for b, y, hops, length in self.route.values():
            assert (b, y) in current and hops <= 4*(P+1)**3
            assert length <= (P+1)*2*(len(V)-1)*7

    def join(self, x, y):
        b, a, h, d = self.route[x]
        c, z, k, f = self.route[y]
        assert (a, b) == (z, c)
        return h+k, d+f


def run(seed, stress):
    rng = Random(seed)
    slots = [(x, x+j) for x in V for j in (1, 4) if x+j in V and (j == 4 or x%4 != 3)]
    live, epochs, births = {}, {}, {}
    ends.clear()
    weight.clear()

    def insert(pair, t):
        e = len(ends)
        ends[e], weight[e], births[e], live[pair] = pair, rng.randint(1, 7), t, e
        return e

    for pair in slots:
        if rng.random() < .84:
            insert(pair, 0)
    for t in range(1 << P):
        deleted = inserted = None
        if t:
            # Prefer attacks on original paths that have many active copies.
            used = Counter(e for obj in epochs.values() for layer in obj.layers.values()
                           for tree in layer.forest for e in tree.edges)
            if len(live) == len(slots) or (len(live) > 10 and rng.random() < .55):
                pair = max(live, key=lambda a: (used[live[a]], rng.random()))
                deleted = live.pop(pair)
            else:
                inserted = insert(rng.choice([a for a in slots if a not in live]), t)
        load = Counter()
        for h in reversed(range(P+1)):
            if t % (1 << h) == 0:
                terminals = V if h == P else set().union(
                    *(ends[e] for e in births if births[e] > epochs[h+1].birth))
                epochs[h] = Epoch(live.values(), terminals, t, h, stress)
            obj = epochs[h]
            obj.step(t, inserted, deleted)
            for layer in obj.layers.values():
                for tree in layer.forest:
                    assert tree.edges <= obj.edges
                    for seq in tree.ids:
                        assert set(seq) <= tree.edges
                        load.update(seq)
        assert max(load.values(), default=0) <= (P+1)**3
        stats['peak_load'] = max(stats['peak_load'], max(load.values(), default=0))
        stats['snapshots'] += 1
        if stress:
            continue

        def trace(x, y, seq, h):
            epoch = epochs[h]
            new = [i for i, e in enumerate(seq) if e not in epoch.edges]
            if not new:
                return epoch.join(x, y)
            assert h > 0
            i, j = new[0], new[-1]
            v = [x]
            for e in seq:
                a, b = ends[e]
                v.append(b if a == v[-1] else a)
            stats['outer_steps'] += 1
            u, d = epoch.join(x, v[i])
            w, f = epoch.join(v[j+1], y)
            if i == j:
                return u+w+1, d+f+weight[seq[i]]
            stats['middle_calls'] += 1
            k, z = trace(v[i+1], v[j], seq[i+1:j], h-1)
            return u+w+2+k, d+f+weight[seq[i]]+weight[seq[j]]+z

        g = adj(V, live.values())
        for x in V:
            dist, par = search(g, x)
            for y in dist:
                if x < y and dist[y] <= RADIUS:
                    hops, length = trace(x, y, walk(par, x, y), P)
                    assert length >= dist[y]
                    assert hops <= (P+1)*(16*(P+1)**3+2)
                    stats['pairs'] += 1
                    stats['max_hops'] = max(stats['max_hops'], hops)


if __name__ == "__main__":
    for seed in range(12):
        run(seed, False)
        run(seed, True)
    assert all(stats[k] > 0 for k in ('middle_calls', 'later_cuts', 'moves', 'output_withdrawals'))
    print('4x4 weighted grid, 12 full and 12 forced split traces')
    for key in sorted(stats):
        print(key, stats[key])
