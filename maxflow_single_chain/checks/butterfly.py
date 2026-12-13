"""M99. Hypercube on persistent slots and a bounded-degree change detector."""
from fractions import Fraction as F
from relay import Relay


class Pack:
    def __init__(self,n,edges,delta,theta):
        assert n>=2 and delta>0 and delta&(delta-1)==0
        self.k = (n-1).bit_length()
        self.t = delta.bit_length()-1
        self.delta = delta
        self.live = set(range(n))
        self.slots = [i%n for i in range(1<<self.k)]
        self.edges = dict(enumerate(edges))
        self.pairs = {}
        self.lines = {}
        self.inc = [set() for _ in range(n)]
        cost = [1]+[1+2*i for i in range(1,self.k+1)]
        for _ in range(self.t):
            cost.append(1+cost[-1]//2+cost[-1]%2)
        cost.append(1+2*cost[-1])
        self.r = r = Relay(theta,2,cost)
        for i in range(len(self.slots)):
            for j in range(1,self.k+1):
                r.add((j,i))
        for i in range(len(self.slots)):
            for j in range(2,self.k+1):
                r.join((j-1,i),(j,i),F(1,2))
                r.join((j-1,i^(1<<(self.k-j))),(j,i),F(1,2))
        for i in range(len(self.slots)):
            for b in range(self.k):
                if not (i>>b)&1:
                    self.attach(i,b)
        for e,(x,y) in self.edges.items():
            r.add((self.k+self.t+1,e))
            for v in (x,y):
                j = len(self.inc[v])
                assert j<delta
                self.inc[v].add(e)
                p = (self.k,v)
                for a in range(1,self.t+1):
                    q = (self.k+a,v,j>>(self.t-a))
                    if q not in r.arcs:
                        r.add(q)
                        r.join(p,q,F(1,2))
                    p = q
                leaf = (self.k+self.t+1,e)
                self.lines[v,e] = p,leaf
                r.join(p,leaf,1)
        r.audit()

    def attach(self,i,b):
        j = i^(1<<b)
        x,y = self.slots[i],self.slots[j]
        if x!=y:
            u = (0,i,b)
            self.r.add(u)
            self.pairs[u] = x,y
            for z in (i,j):
                self.r.join(u,(self.k-b,z),F(1,2))

    def remove(self,e):
        for v in self.edges.pop(e):
            self.inc[v].remove(e)
            self.r.cut(*self.lines.pop((v,e)))

    def prune(self,v):
        for e in list(self.inc[v]):
            self.remove(e)
        self.live.remove(v)
        assert len(self.slots)<=4*len(self.live)
        for i in range(len(self.slots)):
            if self.slots[i]!=v:
                continue
            self.slots[i] = min(self.live,key=self.slots.count)
            for b in range(self.k):
                j = i&~(1<<b)
                u = (0,j,b)
                if u in self.pairs:
                    self.pairs.pop(u)
                    for w in list(self.r.arcs[u]):
                        self.r.cut(u,w)
                    self.r.retire(u)
                self.attach(j,b)
        assert max(map(self.slots.count,self.live))<=4
        self.r.audit()

    def apply(self,x):
        source = {u:self.delta*abs(x[a]-x[b]) for u,(a,b) in self.pairs.items()}
        ideal = self.r.exact(source)
        for e,(u,v) in self.edges.items():
            assert ideal[self.k+self.t+1,e]>=abs(x[u]-x[v])
        for u,z in source.items():
            if z:
                self.r.feed(u,z)
        self.r.audit()
        return sum(source.values())
