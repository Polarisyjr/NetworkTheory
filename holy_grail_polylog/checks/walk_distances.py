"""Increase-only shortest paths. Retire every old tight choice before resettling."""
from heapq import heappush,heappop
from walk_trees import shortest


class Distances:
    def __init__(self,n,arcs,t,H,d,prices,audit):
        self.n,self.arcs,self.t,self.H = n,arcs,t,H
        self.d,self.p,self.audit = d,prices,audit
        self.out = [[] for _ in range(n)]
        self.inc = [[] for _ in range(n)]
        self.tight = [False]*len(arcs)
        self.count = [0]*n
        self.nodes = self.work = 0
        for i,(u,v,_) in enumerate(arcs):
            self.out[u].append(i)
            self.inc[v].append(i)
        for u in range(n):
            self.install(u)

    def install(self,u):
        assert self.count[u]==0
        if self.d[u]>=self.H:
            return
        for i in self.out[u]:
            v = self.arcs[i][1]
            if self.d[u]==self.d[v]+4*self.p[i]:
                self.tight[i] = True
                self.count[u] += 1
        assert u==self.t or self.count[u]>0

    def affected(self,changed):
        d,p,tight = self.d,self.p,self.tight
        bad = []
        def remove(i):
            if tight[i]:
                u = self.arcs[i][0]
                tight[i] = False
                self.count[u] -= 1
                if self.count[u]==0:
                    bad.append(u)
        for i in changed:
            assert tight[i]
            remove(i)
        for v in bad:
            for i in self.inc[v]:
                remove(i)
        self.nodes += len(bad)
        best = {u:self.H for u in bad}
        heap = []
        for u in bad:
            self.work += 1+len(self.out[u])+len(self.inc[u])
            for i in self.out[u]:
                v = self.arcs[i][1]
                if v not in best:
                    best[u] = min(best[u],d[v]+4*p[i])
            if best[u]<self.H:
                heappush(heap,(best[u],u))
        while heap:
            a,v = heappop(heap)
            if a!=best[v]:
                continue
            for i in self.inc[v]:
                u = self.arcs[i][0]
                b = a+4*p[i]
                if u in best and b<best[u]:
                    best[u] = b
                    heappush(heap,(b,u))
        assert all(b>d[u] for u,b in best.items())
        if self.audit:
            dist,_ = shortest(self.n,self.arcs,self.t,p,True)
            for u,a in enumerate(dist):
                assert best.get(u,d[u])==(self.H if a is None else min(self.H,4*a))
        return best
