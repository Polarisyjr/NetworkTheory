"""M86-87. Route omitted arcs through the old hierarchy. Activate chords locally."""
from collections import Counter,deque
from circuit import Gate,CutDP,run
from toprows import TopRows


class Proxy(CutDP):
    def __init__(self,P,C,limit=12,key=None):
        self.P,self.C,self.limit = P,C,limit
        n = len(C.parent)
        self.vertices = [None]*n
        self.h = P.current()
        self.valid = min(self.h)>=256*P.J
        self.p = P.p+[0]*(n-P.n)
        self.z = [P.p[u]-P.p[v] for u,v,_ in P.arcs]
        self.demand = [P.K*P.T*((u==P.s)-(u==P.t)) for u in range(n)]
        self.volume = [0]*P.m
        self.scheduled = [False]*P.m
        self.due = deque()
        self.width = self.reads = self.flushes = self.charge = 0
        self.flips = self.peak = self.live = 0
        self.active = [False]*P.m
        self.top = TopRows(C,self.h)
        self.parts = [(e,None,1) for e in range(P.m)]
        self.copies = [[e] for e in range(P.m)]
        for e,path in enumerate(C.inc):
            for j,s in path:
                self.copies[e].append(len(self.parts))
                self.parts.append((e,j,s))
        self.edges = [None]*len(self.parts)
        self.counts = Counter(range(n))
        for i in range(len(self.parts)):
            self.counts.update(self.scope(i))
        entries = [(True,v) for v in range(n)]+[(False,i) for i in range(len(self.parts))]
        def place(entry):
            vertex,i = entry
            if vertex:
                return i,0
            e,j,_ = self.parts[i]
            if j is not None:
                return j,1
            return min(P.arcs[e][:2]),2
        entries.sort(key=key or place)
        self.root = Gate(self,entries,0,len(entries),None)
        self.unit = 128*P.J*self.root.depth*(1+C.width)
        assert not self.root.border

    def scope(self,i):
        e,j,_ = self.parts[i]
        if j is not None:
            return j,self.C.parent[j]
        return self.P.arcs[e][:2] if self.active[e] else ()

    def factor(self,i):
        e,j,s = self.parts[i]
        return (self.h[e],s) if (j is None)==self.active[e] else (0,0)

    def receive(self,i,step,x,w):
        super().receive(self.parts[i][0],step,x,w)

    def sync(self,edges,anchors=()):
        paths = set()
        def trace(node):
            while node and node not in paths:
                paths.add(node)
                node = node.parent
        for e in edges:
            for i in self.copies[e]:
                trace(self.edges[i])
        for u in anchors:
            trace(self.vertices[u])
        nodes = sorted(paths,key=lambda g:g.level)
        for node in nodes:
            node.push(self)
        return paths

    def refresh(self,e):
        paths = self.sync([e])
        new = self.P.value(e,self.z[e])
        self.valid = self.valid and new>=256*self.P.J
        flips = self.top.change(e,new)
        if flips:
            anchors = {v for f in flips for v in self.P.arcs[f][:2]}
            paths.update(self.sync(flips,anchors))
        for f in flips:
            delta = -1 if self.active[f] else 1
            for v in self.P.arcs[f][:2]:
                self.counts[v] += delta
            self.active[f] = not self.active[f]
            self.live += delta
        self.peak = max(self.peak,self.live)
        self.flips += len(flips)
        self.reads += 1
        self.h[e] = new
        self.volume[e] = 0
        self.scheduled[e] = False
        for node in sorted(paths,key=lambda g:-g.level):
            if flips:
                node.configure(self)
            else:
                node.recompute(self)



def phase(P,C,work,*,kernel_builder=None,beta=None,limit=None,audit=False):
    try:
        D = Proxy(P,C,12 if limit is None else limit)
        start = P.moves
        h = run(D,audit)
        work.steps = P.moves-start
        work.alarms = D.reads
        work.peak = D.peak
        work.frontier = D.width
        work.flips = D.flips
        return P.current() if h is not None else None
    except OverflowError as exc:
        work.reason = str(exc)
        return None
