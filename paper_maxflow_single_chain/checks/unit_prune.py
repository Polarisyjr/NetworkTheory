"""Incremental unit pushes for expander pruning, with fixed original degrees."""
from collections import defaultdict


class Prune:
    def __init__(self,deg,edges,b,outside=None):
        self.g = deg
        self.a = edges
        self.b = b
        self.live = set(range(len(deg)))
        self.arcs = set(range(len(edges)))
        self.inc = [[] for _ in deg]
        for e,(u,v) in enumerate(edges):
            assert u!=v
            self.inc[u].append((e,v,1))
            self.inc[v].append((e,u,-1))
        self.outside = list(outside) if outside is not None else [0]*len(deg)
        assert len(self.outside)==len(deg)
        assert all(d>0 and 0<=k<=d-len(row)
                   for d,row,k in zip(deg,self.inc,self.outside))
        self.H = 8*b*(1+sum(deg).bit_length())
        self.h = [0]*len(deg)
        self.q = [b*k for k in self.outside]
        self.f = [0]*len(edges)
        self.ptr = [0]*len(deg)
        self.full = {}
        self.vol = defaultdict(int)
        self.bucket = defaultdict(set)
        self.deleted = self.pushes = self.removed = self.band = self.long = 0

        for u in self.live:
            self.mark(u)
        self.stabilize()

    def mark(self,u):
        if self.q[u]>self.g[u]:
            self.full[u] = None
        else:
            self.full.pop(u,None)

    def delete(self,e):
        u,v = self.a[e]
        self.arcs.remove(e)
        self.deleted += 1
        self.q[u] += self.b+self.f[e]
        self.q[v] += self.b-self.f[e]
        self.mark(u)
        self.mark(v)
        return self.stabilize()

    def stabilize(self):
        removed = []
        while self.full:
            u,_ = self.full.popitem()
            if self.h[u]==self.H:
                removed.extend(self.trim())
                continue
            while self.ptr[u]<len(self.inc[u]):
                i,v,s = self.inc[u][self.ptr[u]]
                if i in self.arcs and self.h[u]>self.h[v] and s*self.f[i]<self.b:
                    assert self.h[u]==self.h[v]+1
                    self.f[i] += s
                    self.q[u] -= 1
                    self.q[v] += 1
                    self.pushes += 1
                    self.mark(v)
                    break
                self.ptr[u] += 1
            else:
                if self.h[u]:
                    self.bucket[self.h[u]].remove(u)
                    self.vol[self.h[u]] -= self.g[u]
                self.h[u] += 1
                self.bucket[self.h[u]].add(u)
                self.vol[self.h[u]] += self.g[u]
                self.ptr[u] = 0
            self.mark(u)
        return removed

    def trim(self):
        size = 0
        for t in range(self.H,0,-1):
            size += self.vol[t]
            if 8*self.b*self.vol[t]<=size:
                break
        else:
            raise AssertionError('missing level')
        S = set()
        for i in range(t,self.H+1):
            S.update(self.bucket.pop(i,set()))
            self.vol[i] = 0
        self.live.difference_update(S)
        self.removed += size
        delta = 0
        for u in S:
            self.full.pop(u,None)
            for i,v,s in self.inc[u]:
                if i not in self.arcs:
                    continue
                self.arcs.remove(i)
                if v in self.live:
                    z = self.b-s*self.f[i]
                    if self.h[u]>self.h[v]+1:
                        self.long += 1
                        assert z==0
                    else:
                        self.band += 1
                    self.q[v] += z
                    delta += z
                    self.mark(v)
        assert 4*delta<=size
        return S

    def audit(self):
        mass = 0
        for u in self.live:
            d = self.b*self.outside[u]+sum(self.b+s*self.f[i] for i,v,s in self.inc[u] if i not in self.arcs)
            assert self.q[u]==d-sum(s*self.f[i] for i,v,s in self.inc[u])
            assert 0<=self.q[u]<=self.g[u]
            if self.h[u]:
                assert self.q[u]==self.g[u]
            for i,v,s in self.inc[u]:
                if i in self.arcs:
                    assert v in self.live and abs(self.f[i])<=self.b
                    assert self.h[u]<=self.h[v]+1 or s*self.f[i]==self.b
            mass += self.q[u]
        assert 4*mass+3*self.removed<=4*self.b*(2*self.deleted+sum(self.outside))
        assert self.pushes<=8*self.H*self.b*self.b*(self.deleted+sum(self.outside))
