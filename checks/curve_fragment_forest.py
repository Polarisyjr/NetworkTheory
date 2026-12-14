"""One cut level + direct child. Materialize all physical chains and check whole balls."""
from collections import Counter, defaultdict
from fractions import Fraction
from heapq import heappop, heappush
from random import Random

stats = Counter()


def costs(g, word):
    return sum(g[abs(i)][2] for i in word)


def dijkstra(g, source, bound=10**15):
    adj = defaultdict(list)
    for e, (x, y, w) in g.items():
        adj[x].append((e, y, w))
        adj[y].append((e, x, w))
    dist, tree, q = {source: 0}, {}, [(0, source)]
    while q:
        d, x = heappop(q)
        if dist[x] != d:
            continue
        for e, y, w in adj[x]:
            a = d+w
            if a <= bound and a < dist.get(y, 10**15):
                dist[y] = a
                tree[y] = e
                heappush(q, (a, y))
    return dist, set(tree.values())


def cover(g, vertices, r):
    return [dijkstra(g, x, 2*r) for x in sorted(vertices)]


def fragments(nodes, g):
    left = set(nodes)
    while left:
        selected = set(dijkstra(g, min(left))[0])
        yield selected
        left -= selected


class Explicit:
    def __init__(self, now):
        self.now = now
        self.projection, self.parent, self.mark = [], [], []
        self.adj = defaultdict(list)
        self.allocated = {}
        self.counts = Counter()

    def point(self, x, marked=False):
        i = len(self.parent)
        self.projection.append(x)
        self.parent.append(i)
        if marked:
            self.mark.append(i)
        return i

    def root(self, x):
        while x != self.parent[x]:
            x = self.parent[x]
        return x

    def link(self, a, b, edge=None):
        x, y = self.projection[a], self.projection[b]
        if edge is None:
            assert x == y
            cost = 0
        else:
            u, v, cost = self.now[abs(edge)]
            assert (x, y) == ((u, v) if edge > 0 else (v, u))
            self.counts[abs(edge)] += 1
        s, t = self.root(a), self.root(b)
        assert s != t, 'cycle in the explicit forest'
        self.parent[s] = t
        self.adj[a].append((b, cost))
        self.adj[b].append((a, cost))

    def chain(self, key, e):
        assert key not in self.allocated
        x, y, _ = self.now[abs(e)]
        if e < 0:
            x, y = y, x
        a, b = self.point(x), self.point(y)
        self.link(a, b, e)
        self.allocated[key] = (a, b)
        return a, b

    def verify(self, vertices, r, maxdiam, first, owned, witness, owner, touched):
        groups = defaultdict(set)
        restricted = [defaultdict(set), defaultdict(set)]
        for table, labels in zip(restricted, (first, owned)):
            for i in labels:
                table[self.root(i)].add(self.projection[i])
        assert set(self.mark) == first | owned
        for i in self.mark:
            groups[self.root(i)].add(self.projection[i])
        for x in sorted(vertices):
            ball = set(dijkstra(self.now, x, r)[0])
            i, recursive = witness(x)
            assert i in first | owned and self.projection[i] == x
            assert ball <= groups[self.root(i)]
            if recursive:
                assert all(owner[y] in touched for y in ball)
            stats['recursive' if recursive else 'intact'] += 1
            for label, table in zip(('first', 'owned'), restricted):
                stats[label+'_alone_misses'] += not any(ball <= g for g in table.values())
            stats['balls'] += 1
        stats['marks'] += len(self.mark)
        target = set(self.mark)
        def farthest(start):
            best = (0, start)
            stack = [(start, -1, 0)]
            while stack:
                v, p, d = stack.pop()
                if v in target:
                    best = max(best, (d, v))
                for y, w in self.adj[v]:
                    if y != p:
                        stack.append((y, v, d+w))
            return best

        for start in groups:
            _, x = farthest(start)
            assert farthest(x)[0] <= maxdiam
        stats['allocated'] += len(self.allocated)
        stats['vertices'] += len(self.parent)
        stats['states'] += 1


def pieces(template, word, deleted, terminals):
    if template == 0:
        order = sorted(terminals)
        for x, y in zip(order, order[1:]):
            part = tuple(range(x, y))
            if not any(word[j] in deleted for j in part):
                yield part
    else:
        holes = [j for j, e in enumerate(word) if abs(e) in deleted]
        if holes:
            indices = []
            for k in range(1, len(word)+1):
                i = (holes[0]+k) % len(word)
                if abs(word[i]) in deleted:
                    if indices:
                        yield tuple(indices)
                        indices = []
                else:
                    indices.append(i)


def compressed(old, now, templates, terminals):
    holes = old.keys()-now.keys()
    parts, small = {}, {}
    for t, word in templates.items():
        occupied = set()
        for span in pieces(t, word, holes, terminals):
            assert not occupied.intersection(span)
            occupied.update(span)
            first, last = word[span[0]], word[span[-1]]
            start = old[abs(first)][int(first < 0)]
            end = old[abs(last)][int(last > 0)]
            assert {start, end} <= terminals
            if start == end:
                continue
            if any(i > j for i, j in zip(span, span[1:])):
                stats['wraps'] += 1
            idx = len(small)+1
            parts[idx] = (t, span)
            small[idx] = start, end, costs(old, [word[k] for k in span])
    for e in sorted(now.keys()-old.keys()):
        idx = len(small)+1
        parts[idx] = -e, (0,)
        small[idx] = now[e]
    return small, parts


def realize(obj, seqs, copies, parts, deleted):
    # All template positions have private end points. Adjacent unused positions stay joined.
    handles = {}
    for t, word in seqs.items():
        active = {i for i, (typ, _) in parts.items() if typ == t}
        owner = {j: i for i in active for j in parts[i][1]}
        for c in range(copies):
            pos = {}
            for j, e in enumerate(word):
                if abs(e) in deleted:
                    continue
                pos[j] = obj.chain((t, c, j), e)
                if j-1 in pos and owner.get(j) == owner.get(j-1):
                    obj.link(pos[j-1][1], pos[j][0])
            for i in active:
                span = parts[i][1]
                for a, b in zip(span, span[1:]):
                    if a+1 != b:
                        obj.link(pos[a][1], pos[b][0])
                handles[c, i] = pos[span[0]][0], pos[span[-1]][1]
    return handles


def run(seed):
    rng = Random(seed)
    n = 10
    v = set(range(n))
    old = {i+1: (i, i+1, rng.randint(1, 6)) for i in range(n-1)}
    templates = {0: tuple(range(1, n))}
    for e in range(n, n+6):
        x, y = sorted(rng.sample(sorted(v), 2))
        old[e] = (x, y, rng.randint(1, 7))
        word = list(range(x+1, y+1))+[-e]
        k = rng.randrange(len(word))
        templates[e] = tuple(word[k:]+word[:k])
    d = max(Fraction(costs(old, w), old[e][2]) for e, w in templates.items() if e)
    stretch = max(Fraction(sum(old[i][2] for i in range(x+1, y+1)), w) for x, y, w in old.values())
    D = d*(1+stretch)+stretch+1
    r = rng.choice([2, 3, 5, 9])
    initial = cover(old, v, r)
    order = Random(7000+seed)
    owner = {x: order.choice([j for j, (nodes, _) in enumerate(initial)
                              if set(initial[x][0]) <= nodes.keys()]) for x in sorted(v)}
    padded = {x: [j for j, (nodes, _) in enumerate(initial)
                  if dijkstra(old, x, r)[0].keys() <= nodes.keys()] for x in v}
    now, terminals, ins = dict(old), set(), set()
    for tick in range(10):
        if tick:
            if tick%3 == 2:
                x, y = rng.sample(sorted(v), 2)
                now[50+tick] = (x, y, rng.randint(1, 3))
                ins.update((x, y))
            else:
                e = rng.choice(sorted(now))
                x, y, _ = now.pop(e)
            terminals.update((x, y))
        deleted = old.keys()-now.keys()
        small, parts = compressed(old, now, templates, terminals)
        minus_cycles = {i: f for i, f in small.items() if parts[i][0] <= 0}
        for u in sorted(terminals):
            dist = dijkstra(now, u)[0]
            proxy = dijkstra(small, u)[0]
            bare = dijkstra(minus_cycles, u)[0]
            assert set(proxy) == set(dist) & terminals
            for y, a in proxy.items():
                assert dist[y] <= a <= D*dist[y]
                stats['essential'] += y not in bare
                stats['terminal_pairs'] += u != y
        R = 4*r
        next_r = D*(2*R+2*r)
        child = cover(small, terminals, next_r)
        copies = n
        obj = Explicit(now)
        seqs = {**templates, **{-e: (e,) for e in now.keys()-old.keys()}}
        handles = realize(obj, seqs, copies, parts, deleted)
        anchors = defaultdict(list)
        for k, (nodes, tree) in enumerate(child):
            points = {x: obj.point(x) for x in nodes}
            for x in nodes:
                anchors[x].append(points[x])
            for e in tree:
                x, y, _ = small[e]
                a, b = handles[k, e]
                obj.link(points[x], a)
                obj.link(points[y], b)
        for row in anchors.values():
            order.shuffle(row)
        first, owned, hit, ports, representatives = set(), set(), set(), {}, {}
        for j, (nodes, tree) in enumerate(initial):
            remain = {e: now[e] for e in tree if e in now}
            touched = (tree & deleted) or ins.intersection(nodes)
            targets = []
            if touched:
                hit.add(j)
                for block in fragments(nodes, remain):
                    rep = min(block & terminals)
                    targets.append(rep)
                    for x in block:
                        representatives[j, x] = rep
                    assert 0 < len(anchors[rep]) <= copies
            for k in range(copies):
                marks = {x: obj.point(x, k == 0 or owner[x] == j) for x in nodes}
                stats['all_copy_baseline'] += len(nodes)
                for x, i in marks.items():
                    if k == 0:
                        first.add(i)
                    if owner[x] == j:
                        owned.add(i)
                    if k == 0 or owner[x] == j:
                        ports[j, x, k] = i
                for e, (x, y, _) in remain.items():
                    a, b = obj.chain(('ball', j, k, e), e)
                    obj.link(marks[x], a)
                    obj.link(marks[y], b)
                for u in targets:
                    if k < len(anchors[u]):
                        obj.link(marks[u], anchors[u][k])
                        stats['attachments'] += 1
        assert max(obj.counts.values(), default=0) <= (len(templates)+n+1)*copies
        assert max(Counter(obj.projection[i] for i in obj.mark).values()) <= n+copies-1

        def witness(x):
            for j in padded[x]:
                if j not in hit:
                    return ports[j, x, 0], False
            j = owner[x]
            u = representatives[j, x]
            # The direct child's tree centred at u is padded. Locate its shuffled slot.
            row = sorted(terminals).index(u)
            k = sum(u in nodes for nodes, _ in child[:row])
            slot = anchors[u].index(sorted(anchors[u])[k])
            stats['nonfirst_witness'] += slot != 0
            return ports[j, x, slot], True

        obj.verify(v, r, 2*R+4*next_r, first, owned, witness, owner, hit)


def seams():
    # Simulate a cycle with one permanent seam and a changing set of missing edges.
    # Each surviving run is loaned to a distinct child, including the run across the seam.
    rng = Random(34)
    for n in [64, 1024, 16384]:
        holes = set()
        wires = set(range(n-1))
        for _ in range(120):
            pos = rng.randrange(n)
            was_empty = not holes
            old = wires.copy()
            holes.symmetric_difference_update([pos])
            for j in ((pos-1) % n, pos, n-1):
                if j not in holes and (j+1)%n not in holes and (holes or j < n-1):
                    wires.add(j)
                else:
                    wires.discard(j)
            assert len(wires ^ old) <= 3
            assert len(wires) < n
            live = set(range(n))-holes
            expected = set()
            if holes:
                # Read out each borrowed path by its actually connected neighbouring ends.
                for start in holes:
                    t = (start+1)%n
                    while t not in holes:
                        assert t in live
                        live.remove(t)
                        if (t+1)%n not in holes:
                            expected.add(t)
                        t = (t+1)%n
                assert not live
            else:
                expected = set(range(n-1))
            assert wires == expected
            stats['chain_changes'] += 1
            stats['max_seams_changed'] = max(stats['max_seams_changed'], len(wires ^ old))


for seed in range(32):
    run(seed)
seams()
assert stats['essential'] and stats['wraps']
assert stats['first_alone_misses'] and stats['owned_alone_misses']
for key in sorted(stats):
    print(key, stats[key])
