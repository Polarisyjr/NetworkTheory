"""M90. Monotone labels and permanent terminals in the union of h and the old tree."""
from collections import deque


class Promotion:
    def __init__(self,C,arcs,h,old,J,height,beta,anchor=None):
        self.root = len(C.parent)-1 if anchor is None else anchor
        self.n = C.n
        self.J,self.height,self.beta = J,height,beta
        self.arcs = arcs
        self.adj = [[] for _ in C.parent]
        self.w = list(h)+old
        self.degree = [0]*len(C.parent)
        self.rhs = [0]*len(C.parent)
        self.t = [0]*len(C.parent)
        self.overflow = set()
        self.terminals = set()
        self.arrivals = []
        self.frozen = []
        self.queue = deque()
        self.pending = set()
        self.raises = self.visits = 0
        def add(i,u,v):
            self.adj[u].append((v,i))
            self.adj[v].append((u,i))
            self.degree[u] += self.w[i]
            self.degree[v] += self.w[i]
        for e,(u,v,_) in enumerate(arcs):
            assert u!=v
            add(e,u,v)
        for j,p in enumerate(C.parent[:-1]):
            add(len(h)+j,j,p)
        for i in range(self.n):
            self.mark(i)

    def mark(self,v):
        if v!=self.root and v not in self.overflow and v not in self.pending:
            self.pending.add(v)
            self.queue.append(v)

    def change(self,e,a):
        if not a:
            return
        for f in self.frozen:
            f.change(e,a)
        self.w[e] += a
        u,v,_ = self.arcs[e]
        self.degree[u] += a
        self.degree[v] += a
        self.rhs[u] += a*self.t[v]
        self.rhs[v] += a*self.t[u]
        self.mark(u)
        self.mark(v)

    def settle(self,err):
        while self.queue:
            v = self.queue.popleft()
            self.pending.remove(v)
            deg = self.degree[v]
            rhs = self.rhs[v]+(self.J*abs(err[v]) if v<self.n else 0)
            if rhs<=deg*self.t[v]:
                continue
            for f in self.frozen:
                f.capture(v)
                for u,_ in self.adj[v]:
                    f.capture(u)
            if rhs>self.height*deg:
                self.overflow.add(v)
                if v<self.n:
                    self.terminals.add(v)
                    self.arrivals.append(v)
                target = self.height+self.beta
            else:
                target = (rhs+deg-1)//deg
            delta = target-self.t[v]
            self.t[v] = target
            self.raises += 1
            assert delta>0
            for u,e in self.adj[v]:
                self.visits += 1
                self.rhs[u] += delta*self.w[e]
                self.mark(u)
        return self.terminals

    def audit(self,err):
        assert not self.pending
        assert self.terminals=={v for v in self.overflow if v<self.n}
        assert self.visits<=2*len(self.w)*(1+self.height)
        for i,neighbors in enumerate(self.adj):
            assert self.degree[i]==sum(self.w[e] for _,e in neighbors)
            assert self.rhs[i]==sum(self.w[e]*self.t[u] for u,e in neighbors)
            if i==self.root or i in self.overflow:
                continue
            need = self.J*abs(err[i]) if i<self.n else 0
            lhs = sum(self.w[e]*(self.t[i]-self.t[u]) for u,e in neighbors if u not in self.overflow)
            lost = sum(self.w[e] for u,e in neighbors if u in self.overflow)
            assert lhs>=need+self.beta*lost
