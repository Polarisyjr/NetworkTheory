"""Several levels of partition lifting. Use recursive fundamental-cycle cuts or the exact metric."""
from collections import Counter, defaultdict
from heapq import heappop, heappush
from random import Random

stats = Counter()


def shortest(g, x, r=float('inf')):
    adj = defaultdict(list)
    for e, (a, b, w) in g.items():
        adj[a].append((b, w, e))
        adj[b].append((a, w, e))
    dist, parent = {x: 0}, {}
    queue = [(0, x)]
    while queue:
        d, a = heappop(queue)
        if d != dist[a]:
            continue
        for b, w, e in adj[a]:
            if d+w <= r and d+w < dist.get(b, float('inf')):
                dist[b], parent[b] = d+w, e
                heappush(queue, (d+w, b))
    return dist, set(parent.values())


def partition(v, old, r, rng):
    # Pack disjoint SPT balls, then fill unused vertices with singletons.
    left = sorted(v)
    rng.shuffle(left)
    trees = {x: shortest(old, x, 2*r) for x in v}
    rows = []
    while left:
        free, row, pending = set(v), [], []
        for x in left:
            nodes, edges = trees[x]
            if free.issuperset(nodes):
                row.append((set(nodes), edges))
                free.difference_update(nodes)
            else:
                pending.append(x)
        rows.append(row + [({x}, set()) for x in sorted(free)])
        left = [x for x in pending if not any(trees[x][0].keys() <= node_set
                                               for node_set, _ in row)]
    return rows


class Layer:
    def __init__(self):
        self.adj = []
        self.port = {}

    def add(self):
        self.adj.append([])
        return len(self.adj)-1

    def link(self, a, b, w):
        self.adj[a].append((b, w))
        self.adj[b].append((a, w))

    def inspect(self, v, bound):
        assert self.port.keys() == v and len(set(self.port.values())) == len(v)
        marked = {i: x for x, i in self.port.items()}
        seen, label = set(), {}
        for i in range(len(self.adj)):
            if i in seen:
                continue
            # Two sweeps between designated vertices, also testing acyclicity.
            start = i
            for turn in range(2):
                best = (-1, -1)
                stack = [(start, -1, 0)]
                while stack:
                    a, p, d = stack.pop()
                    if turn == 0:
                        assert a not in seen
                        seen.add(a)
                    if a in marked:
                        best = max(best, (d, a))
                        label[marked[a]] = i
                    for b, w in self.adj[a]:
                        if b != p:
                            stack.append((b, a, d+w))
                if best[1] < 0:
                    break
                start = best[1]
                if turn:
                    assert best[0] <= bound
        stats['forest_vertices'] += len(seen)
        return label


def reductions(walk):
    # In this simple grid the endpoint pair determines the physical edge.
    def net(word):
        z = Counter()
        for a, b in zip(word, word[1:]):
            z[min(a, b), max(a, b)] += 1 if a < b else -1
        return z

    reduced, simple, cycles = [walk[0]], [walk[0]], []
    for a, b in zip(walk, walk[1:]):
        if len(reduced) > 1 and reduced[-2] == b:
            reduced.pop()
        else:
            reduced.append(b)
        if b in simple:
            i = simple.index(b)
            cycles.append(simple[i:]+[b])
            del simple[i+1:]
        else:
            simple.append(b)
    original = net(walk)
    signed = net(reduced)
    signed.subtract(original)
    assert not any(signed.values())
    extra = original.copy()
    extra.subtract(net(simple))
    check = extra.copy()
    for cycle in cycles:
        assert cycle[0] == cycle[-1]
        check.subtract(net(cycle))
    assert not any(check.values())
    assert sum(len(c)-1 for c in cycles)+len(simple) == len(walk)
    stats['raw_steps'] += len(walk)-1
    stats['free_steps'] += len(reduced)-1
    stats['simple_steps'] += len(simple)-1
    stats['free_shorter'] += len(reduced) < len(walk)
    stats['nonzero_residuals'] += any(extra.values())
    stats['residual_l1'] += sum(map(abs, extra.values()))
    return len(reduced)-1, len(simple)-1, sum(map(abs, extra.values()))


def cut_graph(v, old, g, t, words, dist):
    """Use a reference forest and every fundamental cycle. Keep explicit grid walks."""
    tree = defaultdict(dict)
    parts = []
    ratio = 1
    deleted = old.keys()-g.keys()
    for e, (x, y, w) in sorted(old.items()):
        # Retired edges go first, forcing holes in the tree as well as the cycles.
        prev, stack = {x: None}, [x]
        while stack and y not in prev:
            a = stack.pop()
            for f, b in tree[a].items():
                if b not in prev:
                    stack.append(b)
                    prev[b] = (a, f)
        if y not in prev:
            tree[x][e], tree[y][e] = y, x
            continue
        cycle, a = [(x, e, y)], y
        while a != x:
            b, f = prev[a]
            cycle.append((a, f, b))
            a = b
        cost = sum(old[f][2] for _, f, _ in cycle)
        ratio = max(ratio, (cost+w-1)//w)
        hole = next((i for i, (_, f, _) in enumerate(cycle) if f in deleted), None)
        if hole is not None:
            part = []
            for arc in cycle[hole+1:]+cycle[:hole+1]:
                if arc[1] in deleted:
                    if part:
                        parts.append(part)
                        stats['cycle_pieces'] += 1
                        part = []
                else:
                    part.append(arc)
    leaves = [x for x in v-t if len(tree[x]) == 1]
    while leaves:
        x = leaves.pop()
        if tree[x]:
            e, y = tree[x].popitem()
            del tree[y][e]
            if y not in t and len(tree[y]) == 1:
                leaves.append(y)
    active = t | {x for x in v if len(tree[x]) > 2}
    used = set()
    for x in sorted(active):
        for e, y in tree[x].items():
            if e in used:
                continue
            part, z = [(x, e, y)], y
            used.add(e)
            while z not in active:
                (f, a), = [(f, a) for f, a in tree[z].items() if f not in used]
                part.append((z, f, a))
                used.add(f)
                z = a
            if any(f in deleted for _, f, _ in part):
                assert len(part) == 1
            else:
                parts.append(part)
    parts += [[(g[e][0], e, g[e][1])] for e in sorted(g.keys()-old.keys())]
    small, walks = {}, {}
    for path in parts:
        x, y = path[0][0], path[-1][2]
        assert x in active and y in active and x != y
        walk, cost = [x], 0
        for a, f, b in path:
            word = words[f] if g[f][0] == a else words[f][::-1]
            assert walk[-1] == word[0] == a and word[-1] == b
            walk.extend(word[1:])
            cost += g[f][2]
        assert len(walk)-1 == cost
        assert all((min(a,b), max(a,b)) in grid_edges for a, b in zip(walk, walk[1:]))
        stats['virtual_edges'] += 1
        free, simple, extra = reductions(walk)
        if seed == 0 and cost == 35 and free == 23 and simple == 3:
            assert extra == 20
            stats['example_residual'] = extra
        if cost > stats['max_walk']:
            stats['max_walk'] = cost
            stats['longest_in_seed'] = seed
            stats['longest_endpoint_distance'] = shortest(root_graph, x)[0][y]
            visits = Counter((min(a, b), max(a, b)) for a, b in zip(walk, walk[1:]))
            stats['longest_edge_load'] = max(visits.values())
            stats['longest_loop_erased'] = simple
            stats['longest_free'] = free
            stats['longest_residual'] = extra
        walks[len(small)] = tuple(walk)
        small[len(small)] = (x, y, cost)
    # ratio bounds both the fundamental cycle cost and reference-tree stretch.
    D = ratio*(1+ratio)+ratio+1
    for x in t:
        d = shortest(small, x)[0]
        assert t & d.keys() == t & dist[x].keys()
        for y in t & d.keys():
            assert dist[x][y] <= d[y] <= D*dist[x][y]
            stats['stretched_pairs'] += d[y] > dist[x][y]
    return active, small, walks, D


def lift(v, g, r, depth, rng, words=None):
    old = dict(g)
    t, inserted = set(), set()
    if depth > 1 and len(v) > 1:
        for e in rng.sample(sorted(g), min(len(g), 1+len(v)//4)):
            x, y, _ = old.pop(e)
            inserted.update((x, y))
        t.update(inserted)
        for i in range(1+len(v)//6):
            x, y = rng.sample(sorted(v), 2)
            old[-1-i] = (x, y, rng.randint(1, 3))
            t.update((x, y))
    dist = {x: shortest(g, x)[0] for x in v}
    rows = partition(v, old, r, rng)
    stats['levels'] += 1
    stats['max_rows'] = max(stats['max_rows'], len(rows))
    near, owner, local, rep = {}, {}, [], {}
    for x in sorted(v):
        ball = shortest(old, x)[0]
        padded = {y for y in ball if ball[y] <= 2*r}
        near[x] = {y for y in ball if ball[y] <= r}
        owner[x] = rng.choice([j for j, row in enumerate(rows)
                               if any(padded <= nodes for nodes, _ in row)])
    witness = {}
    for j, row in enumerate(rows):
        live, anchors = {}, {}
        for nodes, edges in row:
            rem = {e: g[e] for e in edges if e in g}
            live.update(rem)
            if len(rem) == len(edges) and nodes.isdisjoint(inserted):
                for x in nodes:
                    if near[x] <= nodes:
                        witness[x] = j
                continue
            left = set(nodes)
            while left:
                piece = set(shortest(rem, min(left))[0])
                u = rng.choice(sorted(piece & t))
                left -= piece
                anchors[u] = u
                for x in piece:
                    if owner[x] == j:
                        rep[x] = u
        local.append((live, anchors))
    base, k = [], len(rows)
    for live, _ in local:
        layer = Layer()
        layer.port = {x: layer.add() for x in v}
        for a, b, w in live.values():
            layer.link(layer.port[a], layer.port[b], w)
        base.append(layer)
    bound = 4*r
    if t:
        if words is None:
            metric = [(x, y, dist[x][y]) for x in t for y in t if x < y and y in dist[x]]
            children, choose, limit = lift(t, dict(enumerate(metric)), 10*r, depth-1, rng)
        else:
            active, small, walks, D = cut_graph(v, old, g, t, words, dist)
            children, choose, limit = lift(active, small, D*10*r, depth-1, rng, walks)
        bound = 8*r + limit
        for x in v:
            if x not in witness:
                witness[x] = k + choose[rep[x]]
        for layer in children:
            child_ports, layer.port = layer.port, {}
            for j, (live, anchors) in enumerate(local):
                points = {x: layer.add() for x in v}
                for x in v:
                    if owner[x] == j:
                        layer.port[x] = points[x]
                for a, b, w in live.values():
                    layer.link(points[a], points[b], w)
                for u in anchors:
                    layer.link(points[u], child_ports[u], 0)
            base.append(layer)
    labels = [layer.inspect(v, bound) for layer in base]
    for x in v:
        j = witness[x]
        assert all(labels[j][x] == labels[j][y] for y, d in dist[x].items() if d <= r)
        stats['balls'] += 1
        stats['descents'] += j >= k
    stats['max_partitions'] = max(stats['max_partitions'], len(base))
    return base, witness, bound


for mode in ('exact', 'cuts'):
    stats.clear()
    for seed in range(24):
        rng = Random(seed)
        n = 4
        v = set(range(n**3))
        edges = [(x, x+s, 1) for x in sorted(v) for s in (1, n, n*n)
                 if x//s % n < n-1 and (seed == 0 or rng.randrange(5))]
        grid_edges = {(a, b) for a, b, _ in edges}
        root_graph = g = dict(enumerate(edges))
        words = {e: (a, b) for e, (a, b, _) in g.items()} if mode == 'cuts' else None
        lift(v, g, 1, 5, rng, words)
        stats['grids'] += 1
    assert stats['descents'] and stats['levels'] == 120
    if mode == 'cuts':
        assert stats['stretched_pairs'] and stats['cycle_pieces']
        assert stats['example_residual'] and stats['nonzero_residuals']
    for key in sorted(stats):
        print(mode, key, stats[key])
