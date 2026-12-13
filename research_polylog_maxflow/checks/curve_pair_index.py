"""Joint terminal-pair lookup on a fixed two-out prefix."""
from collections import defaultdict
from itertools import combinations
from curve_prefix_pack import expand
from curve_row_weight import depth


def forward(prefix, x, lo, hi):
    # A branch word is stored instead of a list of edge IDs.
    cur = [(x, 0)]
    for j in range(lo, hi):
        row = prefix[j]
        cur = [(row[2*u+r], 2*w+r) for u, w in cur for r in range(2)]
    return cur


def leaves(prefix, x, lo):
    for v, word in forward(prefix, x, lo, len(prefix)):
        for r in range(2):
            yield 2*v+r, 2*word+r


class Index:
    def __init__(self, prefix, h, k=None):
        self.prefix = prefix
        self.n = len(prefix[0])//2
        self.d = len(prefix)+1
        self.h = h
        self.k = self.d if k is None else k
        assert 0 <= h <= self.d and 0 <= self.k <= self.d
        self.left = self.links_to(self.h)
        self.right = self.links_to(self.k)
        self.table = defaultdict(list)
        for x in range(self.n):
            tail = self.starts(x, self.k)
            for v, part in self.starts(x, h):
                for u, word in tail:
                    self.table[v, u].append((x, part, word))
        self.links = sum(map(len, self.left))
        self.backlinks = sum(map(len, self.right))
        self.entries = sum(map(len, self.table.values()))

    def starts(self, x, cut):
        if cut == self.d:
            return list(leaves(self.prefix, x, 0))
        return forward(self.prefix, x, 0, cut)

    def links_to(self, cut):
        if cut == self.d:
            return [[(i, 0)] for i in range(2*self.n)]
        routes = [[] for _ in range(2*self.n)]
        for v in range(self.n):
            for slot, word in leaves(self.prefix, v, cut):
                routes[slot].append((v, word))
        return routes

    def lookup(self, s, t, stats):
        a, b = self.left[s], self.right[t]
        if not a or not b:
            return
        stats['lookups'] += len(a)*len(b)
        for v, lo in a:
            for u, hi in b:
                for x, w, z in self.table.get((v, u), ()):
                    yield x, (w << (self.d-self.h)) | lo, (z << (self.d-self.k)) | hi


class Reverse:
    """No cross product table. Regenerate a slot's ancestors when needed."""
    def __init__(self, prefix):
        self.prefix = prefix
        self.n = len(prefix[0])//2
        self.d = len(prefix)+1
        self.incoming = []
        for layer in reversed(prefix):
            before = [[] for _ in range(self.n)]
            for i, y in enumerate(layer):
                before[y].append(i)
            self.incoming.append(before)

    def parents(self, slot, stats):
        cur = [(slot//2, slot % 2)]
        for j, row in enumerate(self.incoming, 1):
            stats['visits'] += len(cur)
            cur = [(k//2, ((k % 2) << j) | w) for y, w in cur for k in row[y]]
        stats['visits'] += len(cur)
        return cur

    def lookup(self, s, t, stats):
        by_root = defaultdict(list)
        for x, w in self.parents(s, stats):
            by_root[x].append(w)
        for x, w in self.parents(t, stats):
            for left in by_root.get(x, ()):
                yield x, left, w


def trail(prefix, x, a, b):
    """Return the slot pair at each step, oriented by the first branch."""
    d = len(prefix)+1
    if a > b:
        a, b = b, a
    u = v = x
    slots = []
    for j in range(d):
        l = 2*u + ((a >> (d-j-1)) & 1)
        r = 2*v + ((b >> (d-j-1)) & 1)
        if l == r:
            return None
        slots.append((l, r))
        if j < d-1:
            u, v = prefix[j][l], prefix[j][r]
            if u == v:
                return None
    return tuple(slots)


def report(index, labels, stats, observe=None):
    groups = defaultdict(list)
    for slot, y in enumerate(labels):
        groups[y].append(slot)
    stats.update(lookups=0, visits=0, pairs=0, matches=0, candidates=0)
    bits = [0]*index.n
    candidates = []
    for ids in groups.values():
        for s, t in combinations(ids, 2):
            stats['pairs'] += 1
            for x, a, b in index.lookup(s, t, stats):
                if observe is not None:
                    observe(x, a, b)
                stats['matches'] += 1
                bits[x] ^= 1
                slots = trail(index.prefix, x, a, b)
                if slots:
                    candidates.append((x, slots))
    stats['candidates'] = len(candidates)
    return bits, candidates


def pack(n, pairs, stats, d=None, h=None):
    d = depth(n) if d is None else d
    if d < 2:
        return [[(e, 1)] for e, (x, y) in enumerate(pairs) if x == y]
    buckets = [[] for _ in range(n)]
    for i, (x, _) in enumerate(pairs):
        buckets[x].append(i)
    if min(map(len, buckets)) < 2*d:
        stats['short'] = True
        return []
    ids = [[i for row in buckets for i in row[2*j:2*j+2]] for j in range(d)]
    graph = [[pairs[i][1] for i in row] for row in ids]
    lookup = Reverse(graph[:-1]) if h is None else Index(graph[:-1], h)
    _, candidates = report(lookup, graph[-1], stats)
    used = set()
    parent = [None]*n
    cycles = []
    for _, slots in candidates:
        path = [ids[j][s] for j, two in enumerate(slots) for s in two]
        if used.isdisjoint(path):
            used.update(path)
            cycles.extend(expand(pairs, parent, [(e, 1) for e in path]))
    stats['selected'] = len(used)//(2*d)
    return cycles
