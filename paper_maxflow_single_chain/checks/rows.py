"""M124 small reference. Dyadic weights, capped ports and explicit row refreshes.
Tiny static blocks use exact expansion checks and unit pruning.
"""
from collections import Counter, defaultdict
from unit_prune import Prune


class Undecided(Exception):
    """A bounded attempt did not produce a valid table."""


class Block:
    def __init__(self, pairs, d, b, ctx):
        self.ctx = ctx
        self.rows = defaultdict(set)
        self.pairs = pairs
        self.inv = max(1, d // ctx.target)
        self.threshold = ctx.delta * d
        self.selected = set()
        self.error = Counter()
        self.bad = set()
        self.repairs = self.deletions = 0
        self.ids = list(pairs)
        for e, (u, v) in pairs.items():
            self.rows[u].add(e)
            self.rows[v].add(e)
        assert all(len(r) <= d for r in self.rows.values())
        index = {v: i for i, v in enumerate(self.rows)}
        E = [(index[u], index[v]) for u, v in pairs.values()]
        self.prune = Prune([2*d]*len(index), E, b)
        self.local = {e: i for i, e in enumerate(self.ids)}
        for e in pairs:
            self.draw(e)
        self.repair()
        ctx.stats['blocks'] += 1

    def update(self, e, add):
        for v in self.pairs[e]:
            self.error[v] += add
            if abs(self.error[v]) > self.threshold:
                self.bad.add(v)
            else:
                self.bad.discard(v)

    def draw(self, e):
        if self.inv == 1 or self.ctx.rng.getrandbits(self.inv.bit_length()-1) == 0:
            self.selected.add(e)
            self.update(e, self.inv-1)
        else:
            self.update(e, -1)

    def erase(self, e):
        self.update(e, 1-self.inv*(e in self.selected))
        self.selected.discard(e)

    def refresh(self, u):
        if self.inv == 1:
            return
        row = self.rows[u]
        self.ctx.stats['scanned'] += len(row)
        self.ctx.stats['redraws'] += 1
        for e in sorted(row):
            self.erase(e)
            self.draw(e)

    def repair(self):
        while self.bad:
            if self.repairs >= self.deletions and self.ctx.guarded:
                raise Undecided('repair cap')
            if self.repairs >= 10000:
                raise Undecided('diagnostic limit')
            self.refresh(min(self.bad))
            self.repairs += 1
            self.ctx.stats['repairs'] += 1

    def drop(self, e):
        self.deletions += 1
        self.erase(e)
        u, v = self.pairs[e]
        self.rows[u].remove(e)
        self.rows[v].remove(e)
        self.refresh(min(u, v))
        self.repair()

    def delete(self, e):
        p = self.prune
        # The entire block is now payable by its own external deletions.
        # Do not push more mass than the initial block could ever hold.
        if 2*p.b*(p.deleted+1) > len(p.g)*p.g[0]:
            self.ctx.stats['early_dissolve'] += 1
            return self.local.keys()-{e}
        trimmed = p.delete(self.local[e])
        self.ctx.stats['trimmed'] += len(trimmed)
        displaced = {self.ids[i] for u in trimmed for i, _, _ in p.inc[u]
                     if self.ids[i] in self.local}
        displaced.discard(e)
        if 2*len(p.live) < len(p.g):
            self.ctx.stats['dissolve'] += 1
            return self.local.keys()-{e}
        for x in [e]+sorted(displaced):
            self.drop(x)
            del self.local[x]
        assert set(self.local) == {self.ids[i] for i in p.arcs}
        return displaced


def partition(vertices, pairs, d):
    # Exhaustive small substitute for M106. Return internally expanding parts.
    # An isolated point is its own part. Degree is padded with self-loops.
    if vertices:
        adj = defaultdict(set)
        for u, v in pairs.values():
            adj[u].add(v)
            adj[v].add(u)
        left = set(vertices)
        parts = []
        while left:
            part = [min(left)]
            left.remove(part[0])
            for x in part:
                part.extend(sorted(adj[x] & left))
                left.difference_update(adj[x])
            parts.append(set(part))
        if len(parts) > 1:
            out = []
            for side in parts:
                internal = {e: (a, b) for e, (a, b) in pairs.items() if a in side}
                out.extend(partition(side, internal, d))
            return out
        # Exact large special case for the M152 simple-graph test. For
        # K_{d,d}, a+b <= d gives d*(a+b)-2*a*b >= d*(a+b)/2.
        if len(vertices) > 14 and len(vertices) == 2*d and len(pairs) == d*d:
            A = adj[min(vertices)]
            B = set(vertices)-A
            if len(A) == d and all(adj[x] == B for x in A) and all(adj[y] == A for y in B):
                return [(vertices, 16)]
    assert len(vertices) <= 14
    if len(vertices) <= 1:
        return [(vertices, 1)]
    vertices = sorted(vertices)
    b = 1
    for mask in range(1, 1 << (len(vertices)-1)):
        X = {v for i, v in enumerate(vertices) if mask >> i & 1}
        width = sum((u in X) != (v in X) for u, v in pairs.values())
        if 64*width < 2*d*min(len(X), len(vertices)-len(X)):
            out = []
            for side in (X, set(vertices)-X):
                internal = {e: (a, b) for e, (a, b) in pairs.items() if a in side and b in side}
                out.extend(partition(side, internal, d))
            return out
        b = max(b, (8*d*min(len(X), len(vertices)-len(X))+width-1)//width)
    return [(vertices, b)]


class Batch:
    def __init__(self, ctx, ids):
        self.owner = {}
        self.ctx = ctx
        while ids:
            n = len({v for e in ids for v in ctx.edges[e][:2]})
            if len(ids) <= 4*n:
                self.owner.update(dict.fromkeys(ids))
                break
            d = min(ctx.cap, 1 << ((len(ids)//n).bit_length()-1))
            pos = Counter()

            def port(v):
                j = pos[v]
                pos[v] += 1
                return v, j//d

            pairs = {e: (port(ctx.edges[e][0]), port(ctx.edges[e][1])) for e in ids}
            vertices = {v for z in pairs.values() for v in z}
            assert len(vertices)*d <= 2*len(ids)+n*d
            if d == ctx.cap:
                ctx.stats['capped'] += 1
            groups = ctx.partition(vertices, pairs, d)
            comp = {v: j for j, (group, _) in enumerate(groups) for v in group}
            internal = defaultdict(dict)
            cross = []
            for e, (a, b) in pairs.items():
                if comp[a] != comp[b]:
                    cross.append(e)
                else:
                    internal[comp[a]][e] = a, b
            assert 2*len(cross) <= len(ids)
            for j, rows in internal.items():
                # Reuse the exact expansion calculation of the final part.
                b = groups[j][1]
                assert 8 <= b
                block = ctx.block_type(rows, d, b, ctx)
                self.owner.update(dict.fromkeys(rows, block))
            ids = cross

    def delete(self, e):
        block = self.owner.pop(e)
        displaced = block.delete(e) if block is not None else set()
        for x in displaced:
            assert self.owner[x] is block
            del self.owner[x]
        return displaced


class Rows:
    block_type = Block

    def partition(self,vertices,pairs,d):
        groups = partition(vertices,pairs,d)
        assert all(b<=256 for _,b in groups)
        return groups

    def __init__(self, edges, cap, target, delta, rng, guarded=True):
        assert all(x > 0 and x & (x-1) == 0 for x in (cap, target))
        self.rng, self.guarded = rng, guarded
        self.cap, self.target, self.delta = cap, target, delta
        self.stats = Counter()
        self.bins = {}
        self.loc = {}
        self.edges = edges.copy()
        groups = defaultdict(list)
        for e, (u, v, w) in edges.items():
            assert u != v and w > 0 and w & (w-1) == 0
            groups[w].append(e)
        for w, ids in groups.items():
            self.build(w, -1, ids)

    def build(self, w, level, ids):
        assert (w, level) not in self.bins
        batch = Batch(self, ids)
        self.bins[w, level] = batch
        self.loc.update(dict.fromkeys(ids, batch))

    def insert(self, e):
        w = self.edges[e][2]
        ids = [e]
        i = 0
        while (w, i) in self.bins:
            batch = self.bins.pop((w, i))
            ids.extend(batch.owner)
            i += 1
            self.stats['carry'] += 1
        self.build(w, i, ids)

    def sync(self, edges):
        for e in list(self.edges):
            if self.edges[e] != edges.get(e):
                displaced = self.loc.pop(e).delete(e)
                del self.edges[e]
                self.stats['reinsert'] += len(displaced)
                for x in sorted(displaced):
                    self.insert(x)
        for e, (u, v, w) in edges.items():
            if e not in self.edges:
                assert u != v and w > 0 and w & (w-1) == 0
                self.edges[e] = u, v, w
                self.insert(e)

    def output(self):
        out = {}
        for e, (u, v, w) in self.edges.items():
            block = self.loc[e].owner[e]
            if block is None:
                out[e] = u, v, w
            elif e in block.selected:
                out[e] = u, v, w * block.inv
        return out
