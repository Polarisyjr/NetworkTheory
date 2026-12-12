"""Directed blocking flow with cycle pushes and a rooted link-cut forest.

Each selected outgoing arc lives at its tail. Auxiliary inorder runs from
represented root to descendant. A root has no outgoing capacity (infinity).
"""
from math import inf


class Node:
    __slots__ = ('i', 'p', 'l', 'r', 'val', 'minimum', 'tag')

    def __init__(self, i):
        self.i = i
        self.p = self.l = self.r = None
        self.val = self.minimum = inf
        self.tag = 0

    def pull(self):
        self.minimum = min(self.val, self.l.minimum if self.l else inf,
                           self.r.minimum if self.r else inf)

    def sub(self, q):
        self.val -= q
        self.minimum -= q
        self.tag += q

    def push(self):
        if self.tag:
            if self.l:
                self.l.sub(self.tag)
            if self.r:
                self.r.sub(self.tag)
            self.tag = 0

    def top(self):
        return not self.p or (self.p.l is not self and self.p.r is not self)

    def rotate(self):
        p = self.p
        g = p.p
        if not p.top():
            if g.l is p:
                g.l = self
            else:
                g.r = self
        if self is p.l:
            p.l = self.r
            if p.l:
                p.l.p = p
            self.r = p
        else:
            p.r = self.l
            if p.r:
                p.r.p = p
            self.l = p
        p.p = self
        self.p = g
        p.pull()
        self.pull()

    def splay(self):
        stack = [self]
        while not stack[-1].top():
            stack.append(stack[-1].p)
        for v in reversed(stack):
            v.push()
        while not self.top():
            p = self.p
            if not p.top():
                if (self is p.l) == (p is p.p.l):
                    p.rotate()
                else:
                    self.rotate()
            self.rotate()

    def access(self):
        last, v = None, self
        while v:
            v.splay()
            v.r = last
            v.pull()
            last, v = v, v.p
        self.splay()

    def root(self):
        self.access()
        v = self
        while v.l:
            v.push()
            v = v.l
        v.splay()
        return v

    def link(self, parent, capacity):
        self.access()
        assert not self.l and self.val == inf
        self.p, self.val = parent, capacity
        self.pull()

    def cut(self):
        self.access()
        assert self.l and self.val != inf
        self.l.p = None
        self.l = None
        left, self.val = self.val, inf
        self.pull()
        return left


def block(n, arcs, s, t, limit, stats=None):
    """Return (value, flow), allowing circulations. Input capacities positive."""
    assert s != t and limit > 0
    outgoing = [[] for _ in range(n)]
    incoming = [[] for _ in range(n)]
    rem = []
    for i, (a, b, u) in enumerate(arcs):
        assert u > 0
        outgoing[a].append(i)
        incoming[b].append(i)
        rem.append(u)
    pos = [0] * n
    dead = [False] * n
    edge = [None] * n
    nodes = [Node(i) for i in range(n)]
    value = cycles = pushes = links = 0

    def detach(v):
        i = edge[v.i]
        rem[i] = v.cut()
        edge[v.i] = None

    def push_path(v, bound):
        v.access()
        q = min(bound, v.minimum)
        assert q > 0
        v.sub(q)
        # Cut the zero closest to the represented root first. All other
        # exhausted edges stay on the path from v to its new root.
        while v.minimum == 0:
            z = v
            while True:
                z.push()
                if z.l and z.l.minimum == 0:
                    z = z.l
                elif z.val == 0:
                    break
                else:
                    z = z.r
            detach(z)
            v.access()
        return q

    while value < limit and not dead[s]:
        v = nodes[s].root()
        a = v.i
        if a == t:
            value += push_path(nodes[s], limit - value)
            pushes += 1
            continue
        row = outgoing[a]
        while pos[a] < len(row):
            i = row[pos[a]]
            b = arcs[i][1]
            if rem[i] and not dead[b]:
                break
            pos[a] += 1
        else:
            dead[a] = True
            for i in incoming[a]:
                u = arcs[i][0]
                if edge[u] == i:
                    detach(nodes[u])
            continue
        if nodes[b].root() is v:
            rem[i] -= push_path(nodes[b], rem[i])
            cycles += 1
        else:
            edge[a] = i
            v.link(nodes[b], rem[i])
            links += 1
    for a, i in enumerate(edge):
        if i is not None:
            detach(nodes[a])
    assert links <= len(arcs) and cycles + pushes <= len(arcs) + 1
    if stats is not None:
        stats.update(links=links, cycles=cycles, pushes=pushes)
    return value, [u - z for (_, _, u), z in zip(arcs, rem)]


def maximal_circulation(n, arcs):
    """Saturate a hitting set of directed cycles; dummy root visits every vertex."""
    active = [i for i,(_,_,cap) in enumerate(arcs) if cap]
    graph = [arcs[i] for i in active] + [(n,v,1) for v in range(n)]
    _, moves = block(n+2,graph,n,n+1,1)
    assert not any(moves[len(active):])
    x = [0]*len(arcs)
    for i,z in zip(active,moves):
        x[i] = z
    return x
