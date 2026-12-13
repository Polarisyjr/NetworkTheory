"""Publish quotient edits from changed edge IDs and Selector.mark replies only."""
from collections import Counter, defaultdict


class Projection:
    def __init__(self, edges, rep):
        self.edges = {}
        self.inc = defaultdict(set)
        self.out = {}
        self.stats = Counter()
        self.apply([], edges, (), rep)

    def apply(self, remove, insert, moved, rep):
        # The caller supplies the *final* representative map. The old image
        # is recorded by ID even if the representative changed repeatedly.
        dirty = set()
        for e in remove:
            a,b,_ = self.edges.pop(e)
            self.inc[a].remove(e)
            self.inc[b].remove(e)
            dirty.add(e)
            self.stats['removed'] += 1
        for v in set(moved):
            inc = self.inc[v]
            self.stats['visits'] += len(inc)
            dirty.update(inc)
        for e,row in insert.items():
            a,b,_ = row
            assert a != b and e not in self.edges
            self.edges[e] = row
            self.inc[a].add(e)
            self.inc[b].add(e)
            dirty.add(e)
            self.stats['born'] += 1
        self.stats['dirty'] += len(dirty)
        gone, new = set(), {}
        for e in dirty:
            prev = self.out.get(e)
            now = None
            if e in self.edges:
                u,v,w = self.edges[e]
                if rep[u] != rep[v]:
                    now = rep[u],rep[v],w
            if now == prev:
                continue
            if prev is not None:
                gone.add(e)
                del self.out[e]
            if now is not None:
                self.out[e] = new[e] = now
                if prev is None and e not in insert:
                    self.stats['exposed'] += 1
        self.stats['published'] += len(gone)+len(new)
        return gone,new
