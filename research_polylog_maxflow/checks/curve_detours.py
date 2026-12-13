"""Short bottleneck paths and lazy signed incidence changes, in integer units."""
from collections import defaultdict
from heapq import heappush,heappop
from curve_boxes import Grid


def axis(edge):
    p,q = edge
    return next(i for i in range(3) if p[i]!=q[i])


def line(edge):
    i = axis(edge)
    p = min(edge)
    return (i,p[:i]+p[i+1:]),p[i]


def blocks(x,y,L):
    """Disjoint dyadic cover of [x,y)."""
    while x<y:
        b = min(x&-x if x else L,1<<((y-x).bit_length()-1))
        yield x,b
        x += b


def ancestors(x,L):
    b = 1
    while b<=L:
        yield (x//b*b,b)
        b *= 2


class Record:
    def __init__(self):
        self.net = self.spent = 0
        self.active = {}

    def stop(self,t):
        if self.active:
            group,sign,start,paid = self.active.pop(t)
            self.net += sign*(group.net-start)
            self.spent += group.abs-paid
            group.delete((self,t))

    def start(self,t,group,sign,limit):
        assert not self.active
        self.active[t] = group,sign,group.net,group.abs
        group.set((self,t),group.abs+limit-self.spent)

    def read(self):
        x,y = self.net,self.spent
        for group,sign,start,paid in self.active.values():
            x += sign*(group.net-start)
            y += group.abs-paid
        return x,y


class Group:
    def __init__(self):
        self.net = self.abs = self.serial = 0
        self.heap = []
        self.live = {}

    def set(self,key,t):
        self.serial += 1
        self.live[key] = self.serial
        heappush(self.heap,(t,self.serial,key))

    def delete(self,key):
        del self.live[key]

    def add(self,t):
        self.net += t
        self.abs += abs(t)
        while self.heap and self.heap[0][0]<=self.abs:
            _,serial,key = heappop(self.heap)
            if self.live.get(key)==serial:
                yield key[1]


class Overlay:
    def __init__(self,L,seed,h=3):
        self.grid = Grid(L,seed,missing_edges=True)
        self.h = h
        self.edges = self.grid.edges[:-1]
        self.virtual = sorted(e for e in self.grid.paths if e[0][0]!=e[1][0]
                              or e[0][0] not in (0,L))
        self.adj = defaultdict(list)
        for f,(p,q) in enumerate(self.edges):
            self.adj[p].append((q,f,1))
            self.adj[q].append((p,f,-1))
        self.weights = [1]*len(self.edges)
        self.groups = defaultdict(Group)
        self.records = [defaultdict(Record) for e in self.edges]
        self.quota = [20]*len(self.edges)
        self.base = [0]*len(self.edges)
        self.routes = {}
        self.price = {}
        self.near = defaultdict(set)
        for e in self.virtual:
            for f,pair in enumerate(self.edges):
                if sum(abs(i-j) for i,j in zip(e[0],min(pair)))<=h+1:
                    self.near[f].add(e)
            self.install(e)

    def best(self,e):
        # A local search. States with different numbers of steps are distinct.
        start,end = e
        seen = set()
        q = [(0,0,start,())]
        while q:
            val,level,u,path = heappop(q)
            if u==end:
                assert len(set(f for f,b in path))==len(path)
                return val,path
            if (level,u) in seen or level==self.h:
                continue
            seen.add((level,u))
            for v,f,b in self.adj[u]:
                heappush(q,(max(val,self.weights[f]),level+1,v,path+((f,b),)))
        raise AssertionError(e)

    def install(self,e):
        val,path = self.best(e)
        self.price[e] = val
        if self.routes.get(e)==path:
            return 0
        name,x = line(e)
        for a in ancestors(x,self.grid.L):
            key = (name,a)
            for f,sign in self.routes.get(e,()):
                self.records[f][e,a].stop(f)
            for f,sign in path:
                self.records[f][e,a].start(f,self.groups[key],sign,self.quota[f])
        self.routes[e] = path
        return 1

    def reweight(self,f,w):
        self.weights[f] = w
        return sum(self.install(e) for e in sorted(self.near[f]))

    def read(self,f):
        return self.base[f]+sum(r.read()[0] for r in self.records[f].values())

    def due(self,f):
        return any(r.read()[1]>=self.quota[f] for r in self.records[f].values())

    def settle(self,f,k):
        self.base[f] = self.read(f)
        self.quota[f] = k
        for r in self.records[f].values():
            if r.active:
                group,sign,_,_ = r.active[f]
                r.stop(f)
                r.net = r.spent = 0
                r.start(f,group,sign,k)
            else:
                r.net = r.spent = 0

    def move(self,name,x,y,t):
        due = set()
        for a in blocks(x,y,self.grid.L):
            due.update(self.groups[name,a].add(t))
        return due
