"""Exact incremental joins on independent layers. One edge id per layer in a path."""
from collections import defaultdict
from curve_reuse import plan


def discard(mapping,key,item):
    values = mapping[key]
    values.remove(item)
    if not values:
        del mapping[key]


class Table:
    def __init__(self,next_bits):
        self.by_edge = defaultdict(set)
        self.start = defaultdict(set)
        self.end = defaultdict(set)
        self.rows = set()
        self.mask = (1<<next_bits)-1

    def keys(self,p,pairs):
        a,b = pairs[p[0]][0],pairs[p[-1]][1]
        return (a,b&self.mask),(b,a&self.mask)

    def add(self,p,pairs):
        assert p not in self.rows
        self.rows.add(p)
        u,v = self.keys(p,pairs)
        self.start[u].add(p)
        self.end[v].add(p)
        for f in p:
            self.by_edge[f].add(p)

    def delete(self,p,pairs):
        self.rows.remove(p)
        u,v = self.keys(p,pairs)
        discard(self.start,u,p)
        discard(self.end,v,p)
        for f in p:
            discard(self.by_edge,f,p)


class Dynamic:
    def __init__(self,n,b,h,pairs):
        self.w,self.cuts = plan(b,h)
        self.n = n
        self.k = self.w<<h
        self.h = h
        self.pairs = list(pairs)
        assert len(pairs)==2*n*self.k and n%(1<<b)==0
        self.forward = defaultdict(set)
        self.reverse = defaultdict(set)
        for f in range(len(pairs)):
            self.link(f)
        self.tables = [[Table(self.cuts[min(i+1,h)]) for _ in range(1<<(h-i))]
                       for i in range(h+1)]
        for j,t in enumerate(self.tables[0]):
            for f in range(2*n*self.w*j,2*n*(self.w*j+1)):
                for p in self.base(f):
                    t.add(p,pairs)
        for i in range(h):
            for j,t in enumerate(self.tables[i+1]):
                for p in self.tables[i][2*j].rows:
                    for q in self.extend(i,2*j,p):
                        t.add(q,pairs)
        self.root = self.tables[-1][0]
        self.chosen = set()
        self.used = set()
        for p in self.root.rows:
            self.try_add(p)

    def link(self,f):
        a,b = self.pairs[f]
        i = f//(2*self.n)
        self.forward[i,a].add(f)
        self.reverse[i,b].add(f)

    def base(self,f):
        i = f//(2*self.n)
        j = i-i%self.w
        left = [(f,)]
        for l in range(i-1,j-1,-1):
            left = [(g,)+p for p in left
                    for g in self.reverse.get((l,self.pairs[p[0]][0]),())]
        right = [(f,)]
        for l in range(i+1,j+self.w):
            right = [p+(g,) for p in right
                     for g in self.forward.get((l,self.pairs[p[-1]][1]),())]
        for p in left:
            for q in right:
                yield p+q[1:]

    def extend(self,i,j,p):
        t = self.tables[i][j^1]
        start,end = t.keys(p,self.pairs)
        if j%2:
            for q in t.end.get(start,()):
                yield q+p
        else:
            for q in t.start.get(end,()):
                yield p+q

    def try_add(self,p):
        if self.used.isdisjoint(p):
            self.chosen.add(p)
            self.used.update(p)

    def replace(self,f,new):
        # Only the original edge ids are used as inverted indices, at all levels.
        i = f//(2*self.n)
        block = i//self.w
        retry = set()
        old = self.root.by_edge.get(f,set())
        for p in old:
            if p in self.chosen:
                self.chosen.remove(p)
                self.used.difference_update(p)
                for g in p:
                    retry.update(self.root.by_edge[g])
        changes = []
        for level,tables in enumerate(self.tables):
            t = tables[block>>level]
            rows = list(t.by_edge.get(f,()))
            changes.append(len(rows))
            for p in rows:
                t.delete(p,self.pairs)
        for p in retry:
            if p in self.root.rows:
                self.try_add(p)
        a,b = self.pairs[f]
        discard(self.forward,(i,a),f)
        discard(self.reverse,(i,b),f)
        self.pairs[f] = new
        self.link(f)
        rows = list(self.base(f))
        for level,tables in enumerate(self.tables):
            j = block>>level
            changes[level] += len(rows)
            for p in rows:
                tables[j].add(p,self.pairs)
            if level<self.h:
                rows = [q for p in rows for q in self.extend(level,j,p)]
        for p in rows:
            self.try_add(p)
        return changes
