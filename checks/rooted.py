"""M103. Slow reference for a shrinking rooted forest and its fixed-tree cuts."""
from collections import Counter


class Rooted:
    def __init__(self,n,tree,g):
        self.n = n
        self.G = dict(enumerate(g))
        self.initial = self.G.copy()
        self.adj = [[] for i in range(n)]
        for a,b in tree:
            self.adj[a].append(b)
            self.adj[b].append(a)
        self.chain = [[] for i in range(n)]
        self.decompose(list(range(n)))
        r = self.chain[0][0]
        self.par,self.order = self.bfs(r,set(range(n)))
        self.post = {i:{i} for i in self.order}
        for v in reversed(self.order[1:]):
            self.post[self.par[v]].update(self.post[v])
        self.cap = {i:self.width(self.post[i],self.G) for i in self.order[1:]}
        self.base = set()
        self.cut = set()
        self.old = [set() for i in self.order]
        self.mark(r)

    def width(self,X,g):
        return sum(w for a,b,w in g.values() if (a in X)!=(b in X))

    def bfs(self,r,S):
        par,order = {r:None},[r]
        for x in order:
            for u in self.adj[x]:
                if u in S and u not in par:
                    par[u] = x
                    order.append(u)
        return par,order

    def decompose(self,V):
        p,q = self.bfs(V[0],set(V))
        size = Counter()
        for v in reversed(q):
            size[v] += 1
            if size[v]*2>=len(V):
                break
            size[p[v]] += size[v]
        for u in V:
            self.chain[u].append(v)
        left = set(V)-{v}
        for u in self.adj[v]:
            if u in left:
                _,part = self.bfs(u,left)
                self.decompose(part)

    def lca(self,u,v):
        while v not in self.post[u]:
            u = self.par[u]
        return u

    def mark(self,v):
        self.base.update(self.chain[v])
        self.roots = self.base|{self.lca(u,w) for u in self.base for w in self.base}
        self.choice = {}
        for u in self.roots:
            if self.par[u] is None:
                continue
            path = [u]
            while self.par[path[-1]] not in self.roots:
                path.append(self.par[path[-1]])
            f = min(path,key=lambda i:(self.cap[i],i))
            for i in path:
                self.choice[i] = f
        cut = set(self.choice.values())
        assert self.cut<=cut and len(cut)==len(self.roots)-1
        self.cut = cut
        rep = {}
        for u in self.roots:
            todo = [u]
            for x in todo:
                assert x not in rep
                rep[x] = u
                for z in self.adj[x]:
                    child = z if self.par[z]==x else x
                    if child not in self.cut and z not in rep:
                        todo.append(z)
        assert len(rep)==self.n
        for i,u in rep.items():
            path = self.chain[i]
            possible = set(path)|{self.lca(a,b) for a in path for b in path}
            assert u in possible
            if hasattr(self,'rep') and u!=self.rep[i]:
                assert u not in self.old[i]
            self.old[i].add(u)
        self.rep = rep

    def side(self,i):
        assert i not in self.cut
        x = self.post[i]
        if i not in self.choice:
            return x
        f = self.choice[i]
        return x^self.post[f]

    def audit(self,z):
        # The HLD structure can maintain only these signed point values.
        y = z.copy()
        for v,u in self.rep.items():
            y[u] -= z[v]
        bills = {}
        for i in self.cap.keys()-self.cut:
            X = self.side(i)
            v = self.par[i]
            assert X and X.isdisjoint(self.roots)
            assert (i in X)!=(v in X)
            assert all(self.rep[x]==self.rep[i] for x in X)
            assert self.width(X,self.G)<=2*self.cap[i]
            sign = 1 if i in X else -1
            assert sum(z[x] for x in X)==sign*sum(y[x] for x in self.post[i])
            bills[i] = X
        # A test potential with a linear combination of component cuts.
        p = [z[self.rep[v]] for v in range(self.n)]
        for i,X in bills.items():
            for v in X:
                p[v] += z[i]
        assert all(abs(p[i]-p[self.par[i]])==abs(z[i]) for i in bills)
        projected = sum(w*abs(p[self.rep[x]]-p[self.rep[v]]) for x,v,w in self.G.values())
        original = sum(w*abs(p[x]-p[v]) for x,v,w in self.G.values())
        extra = sum(2*self.cap[i]*abs(z[i]) for i in bills)
        assert abs(projected-original)<=extra
        return len(bills)
