"""M130 prefix Euler tours and ordered batches with permanent physical anchors."""
from collections import Counter, defaultdict
from tour import Tour


class Prefix:
    def __init__(self, n, stats):
        self.t = Tour(n)
        self.refs = [set() for _ in range(n)]
        self.roots = set(range(n))
        self.edges = {}
        self.stats = stats
        for node in self.t.node:
            node.mark(1)

    def update(self, x):
        self.t.node[x].mark(int(x in self.roots) | (2 if self.refs[x] else 0))

    def put(self, x, key):
        self.refs[x].add(key)
        self.update(x)

    def drop(self, x, key):
        self.refs[x].remove(key)
        self.update(x)

    def root(self, x):
        return self.t.node[x].root().witness(1).v

    def flagged(self, r):
        if r and r.any & 2:
            if r.flags & 2:
                yield from self.refs[r.v]
            yield from self.flagged(r.l)
            yield from self.flagged(r.r)

    def sync(self, edges, roots, install=False, audit=None):
        old = self.roots
        if not install:
            assert old <= roots and edges.items() <= self.edges.items()
        else:
            assert not any(self.refs)
        for e in sorted(self.edges):
            if self.edges[e] != edges.get(e):
                self.t.cut(e)
                if audit:
                    audit()
        for e, (u, v) in edges.items():
            if self.edges.get(e) != (u, v):
                self.t.link(e, u, v)
        self.edges = edges.copy()
        self.roots = roots.copy()
        for x in old ^ roots:
            self.update(x)
        assert len(roots) == len(self.t.node)-len(edges)
        assert all(self.root(r) == r for r in roots)
        return {k for r in roots-old for k in self.flagged(self.t.node[r].root())}


class Group:
    def __init__(self, pref, ids, rows, cap):
        self.pref = pref
        self.blocks = []
        self.ports = {}
        self.broken = set()
        parts = defaultdict(list)
        for e in ids:
            for j, x in enumerate(rows[e][:2]):
                parts[pref.root(x)].append((pref.t.node[x].rank(), e, j, x))
        for part in parts.values():
            part.sort()
            for i in range(0, len(part), cap):
                block = part[i:i+cap]
                key = len(self.blocks)
                for rank, e, j, x in block:
                    self.ports[e, j] = key
                self.blocks.append(tuple(x for _, _, _, x in block))
                for x in set(self.blocks[key]):
                    pref.put(x, (self, key))
        self.live = {e: (self.ports[e, 0], self.ports[e, 1]) for e in ids}
        self.marked = set()

    def clear(self):
        for i, block in enumerate(self.blocks):
            if i not in self.broken:
                for x in set(block):
                    self.pref.drop(x, (self, i))

    def cut_audit(self):
        # Check each raw cut, before even the new component roots are marked.
        broken = {i for i, B in enumerate(self.blocks)
                  if any(not self.pref.t.connected(B[0], x) for x in B)}
        assert self.marked <= broken and len(broken-self.marked) <= 2
        self.pref.stats['double'] += len(broken-self.marked) == 2
        self.pref.stats['cut_group'] += 1
        self.marked = broken

    def retire(self, i):
        self.broken.add(i)
        for x in set(self.blocks[i]):
            self.pref.drop(x, (self, i))

    def anchor(self, i):
        return self.blocks[i][0]


class Exact:
    """Diagnostic dense kernel, exact recompression of edges between copy pairs."""
    def __init__(self, pref, v, cap, stats):
        self.pref, self.limit, self.cap, self.stats = pref, v*cap, cap, stats
        self.rows = {}
        self.groups = []
        self.buffer = set()
        self.loops = set()
        self.id_map = {}
        self.out = {}
        self.next_id = 0
        self.projected = {}

    def clear(self):
        for G in self.groups:
            G.clear()
        for e in self.loops:
            for x in set(self.rows[e][:2]):
                self.pref.drop(x, ('loop', e))
        self.id_map = {}
        self.rows = {}
        self.groups = []
        self.buffer = set()
        self.loops = set()
        self.out = {}
        self.projected = {}

    def emit(self):
        raw = {('direct', e): self.rows[e] for e in self.buffer}
        for i, g in enumerate(self.groups):
            by_pair = Counter()
            for e, (u, v) in g.live.items():
                assert u not in g.broken and v not in g.broken
                x, y, w = self.rows[e]
                assert self.pref.root(g.anchor(u)) == self.pref.root(x)
                assert self.pref.root(g.anchor(v)) == self.pref.root(y)
                by_pair[min(u,v), max(u,v)] += w
            for (u,v), w in by_pair.items():
                while w:
                    z = w & -w
                    raw['pair', i, u, v, z] = g.anchor(u), g.anchor(v), z
                    w -= z
        ids = {}
        for k in raw:
            if k not in self.id_map:
                self.next_id += 1
                ids[k] = self.next_id
            else:
                ids[k] = self.id_map[k]
                assert self.out[ids[k]] == raw[k]
        self.id_map = ids
        out = {ids[k]: row for k, row in raw.items()}
        projected = {e: (self.pref.root(a), self.pref.root(b), w) for e, (a,b,w) in out.items()}
        self.stats['intact_moves'] += sum(e in self.projected and self.projected[e] != row
                                          for e, row in projected.items())
        self.stats['births'] += len(out.keys()-self.out.keys())
        self.projected, self.out = projected, out
        return self.out

    def sync(self, rows, forest, roots, install=False):
        pref = self.pref
        def charge():
            for g in self.groups:
                g.cut_audit()
        changed = pref.sync(forest, roots, install, charge)
        old = self.rows
        for e in old.keys() & rows.keys():
            assert old[e] == rows[e], (e, old[e], rows[e])
        self.rows = rows.copy()
        # Enumerate only copies with a changed endpoint using the Euler flags.
        for g, i in changed:
            if g == 'loop':
                continue
            if any(pref.root(x) != pref.root(g.anchor(i)) for x in g.blocks[i]):
                self.stats['retired'] += 1
                g.retire(i)
        for g in self.groups:
            assert g.marked == g.broken
            for e, (u, v) in list(g.live.items()):
                if e not in rows:
                    del g.live[e]
                elif u in g.broken or v in g.broken:
                    self.buffer.add(e)
                    del g.live[e]
                    self.stats['evicted'] += 1
        self.buffer.intersection_update(rows)
        for e in sorted(self.loops):
            x,y,_ = old[e]
            if e not in rows or pref.root(x) != pref.root(y):
                if e in rows:
                    assert ('loop', e) in changed
                    self.stats['exposed'] += 1
                    self.buffer.add(e)
                for z in {x,y}:
                    pref.drop(z, ('loop', e))
                self.loops.remove(e)
        for e in rows.keys()-old.keys():
            x, y, _ = rows[e]
            if pref.root(x) == pref.root(y):
                self.loops.add(e)
                for z in {x,y}:
                    pref.put(z, ('loop', e))
            else:
                self.buffer.add(e)
        while len(self.buffer) >= self.limit:
            batch = sorted(self.buffer)[:self.limit]
            self.groups.append(Group(pref, batch, rows, self.cap))
            self.buffer.difference_update(batch)
            self.stats['groups'] += 1
        owned = Counter(list(self.buffer) + list(self.loops) +
                        [e for g in self.groups for e in g.live])
        assert owned == Counter(rows.keys())
        return self.emit()
