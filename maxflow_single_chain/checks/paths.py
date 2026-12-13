"""M162. Decremental forest selector. Edge IDs are static child vertices.

The gradient and fundamental capacities are frozen at installation. An
activation returns the list of detached vertices, new roots and retired
edges. This module never constructs the vertex set of a candidate cut.
"""
from collections import Counter
from heapq import heappop, heappush


def merge(x, y):
    if x is None:
        return y
    if y is None:
        return x
    return min(x[0], y[0]), max(x[1], y[1]), max(x[2], y[2])


class Path:
    """An upward path is built once and only subdivided thereafter."""
    def __init__(self, ids, entries):
        self.ids = ids
        n = len(ids)
        self.table = a = [None]*n + [entries[e] for e in ids]
        for i in range(n-1, 0, -1):
            a[i] = merge(a[2*i], a[2*i+1])

    def query(self, lo, hi):
        a, n = self.table, len(self.ids)
        l, r, result = n+lo, n+hi, None
        while l < r:
            if l & 1:
                result = merge(result, a[l])
                l += 1
            if r & 1:
                r -= 1
                result = merge(result, a[r])
            l //= 2
            r //= 2
        return result


class Segment:
    def __init__(self, path, lo, hi):
        self.path, self.lo, self.hi = path, lo, hi
        self.ticket = None
        self.cut = None


class Selector:
    def __init__(self, par, cap, gradient, J):
        """par[0] = None, integer IDs 0..n-1. cap is indexed by children 1..n-1."""
        n = len(par)
        assert n and par[0] is None and len(gradient) == n and J > 0
        self.par = list(par)
        self.cap = dict(cap)
        self.J = J
        self.adj = [[] for _ in par]
        for x in range(1,n):
            y = par[x]
            self.adj[x].append(y)
            self.adj[y].append(x)
        order = [0]
        for u in order:
            order.extend(v for v in self.adj[u] if v != par[u])
        assert len(order) == n
        self.initial = list(gradient)
        self.b = list(gradient)
        self.stats = Counter()
        self.rep = [0]*n
        self.mass = {0: sum(gradient)}
        self.size = {0:n}
        self.roots = {0}
        self.cut = set()
        self.owner = [None]*n
        self.pos = [None]*n
        self.entries = [None]*n
        self.heap, self.live = [], set()
        self.version = 0
        for v in reversed(order[1:]):
            self.b[par[v]] += self.b[v]
            u, z = self.cap[v], J*self.b[v]
            assert u >= 0
            self.entries[v] = (u,v), (z-2*u,-v), (-z-2*u,-v)
            self.offer(abs(z)-2*u, v, -v)

    def offer(self, score, edge, ticket):
        # Only positive scores can be legal. Tickets also distinguish a
        # retagged segment whose winning edge and value happen to coincide.
        if score > 0:
            self.live.add(ticket)
            heappush(self.heap, (-score, edge, ticket))
            self.stats['push'] += 1

    def publish(self, seg):
        (_,f), (pos,i), (neg,j) = seg.path.query(seg.lo, seg.hi)
        seg.cut = f
        self.version += 1
        seg.ticket = self.version
        d = self.J*self.b[f]
        score, minus = max((pos-d,i),(neg+d,j))
        self.offer(score, -minus, seg.ticket)
        return f

    def split(self, w):
        seg = self.owner[w]
        p = self.pos[w]
        assert seg.lo < p < seg.hi
        self.live.discard(seg.ticket)
        old = seg.cut
        if p-seg.lo <= seg.hi-p:
            small = Segment(seg.path,seg.lo,p)
            seg.lo = p
        else:
            small = Segment(seg.path,p,seg.hi)
            seg.hi = p
        for j in range(small.lo,small.hi):
            self.owner[seg.path.ids[j]] = small
        self.stats['retag'] += small.hi-small.lo
        self.stats['split'] += 1
        cuts = {self.publish(seg),self.publish(small)}
        assert len(cuts) == 2 and old in cuts
        cuts.remove(old)
        return cuts.pop()

    def extend(self, x):
        # Follow only edges never visited on a previous extension.
        w, ids = x, []
        while w and self.owner[w] is None:
            ids.append(w)
            w = self.par[w]
        born, remove = [x], []
        if w not in self.roots:
            remove.append(self.split(w))
            if w != x:
                born.append(w)
        if ids:
            seg = Segment(Path(ids,self.entries),0,len(ids))
            for j,e in enumerate(ids):
                self.owner[e],self.pos[e] = seg,j
                self.live.discard(-e)
            self.stats['extend'] += len(ids)
            remove.append(self.publish(seg))
        assert len(remove) == len(born) and self.cut.isdisjoint(remove)
        self.cut.update(remove)
        self.roots.update(born)
        return born,remove

    def isolate(self, x):
        """The wrapper calls this only on a nonroot."""
        a = self.rep[x]
        born, remove = self.extend(x)
        parts = {}
        for r in born:
            todo = [r]
            z = 0
            for u in todo:
                assert self.rep[u] == a
                self.rep[u] = r
                z += self.initial[u]
                self.stats['scanned'] += 1+len(self.adj[u])
                for v in self.adj[u]:
                    e = v if self.par[v]==u else u
                    if e not in self.cut and self.rep[v]!=r:
                        todo.append(v)
            self.size[a] -= len(todo)
            self.mass[a] -= z
            self.size[r], self.mass[r] = len(todo),z
            parts[r] = todo
        assert self.size[a] >= 1 and self.rep[a] == a
        return parts,remove

    def centroid(self, block):
        # Root at the least ID to tie-break as in the slow reference.
        src = min(block)
        root = self.rep[src]
        par, order = {src:None}, [src]
        for v in order:
            self.stats['center_scan'] += 1+len(self.adj[v])
            for u in self.adj[v]:
                if u != par[v] and self.rep[u]==root:
                    par[u] = v
                    order.append(u)
        assert len(order)==len(block)
        sizes = Counter()
        for v in reversed(order):
            sizes[v] += 1
            if 2*sizes[v] >= len(order):
                return v
            sizes[par[v]] += sizes[v]
        raise AssertionError

    def mark(self, x):
        if x in self.roots:
            return [],[],[]
        old = self.rep[x]
        n = self.size[old]
        parts, remove = self.isolate(x)
        moved = [u for part in parts.values() for u in part]
        born = list(parts)
        for part in parts.values():
            if 2*len(part)>n:
                self.stats['heavy'] += 1
                center = self.centroid(part)
                if center not in self.roots:
                    extra, cut = self.isolate(center)
                    born.extend(extra)
                    remove.extend(cut)
                break
        assert len(born)==len(remove)<=4
        return moved,born,remove

    def add_root_mass(self, x, delta):
        assert x in self.roots
        self.mass[x] += delta

    def descriptor(self, e):
        """An endpoint inside the root-free side and its signed demand."""
        assert e not in self.cut and e
        seg = self.owner[e]
        if seg is None:
            return e,self.b[e]
        f = seg.cut
        if self.pos[e] < self.pos[f]:
            return self.par[e],self.b[f]-self.b[e]
        return e,self.b[e]-self.b[f]

    def best(self):
        while self.heap and self.heap[0][2] not in self.live:
            heappop(self.heap)
            self.stats['stale'] += 1
        if not self.heap:
            return None
        neg,e,_ = self.heap[0]
        v,z = self.descriptor(e)
        cost = 2*self.cap[e]
        assert self.J*abs(z)-cost == -neg > 0
        return e,v,z,cost
