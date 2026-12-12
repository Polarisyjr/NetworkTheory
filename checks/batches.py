"""M91. Binary merging of terminal waves and lazy snapshots for boundary certificates."""
from dataclasses import dataclass
from heapq import heapify,heappop,heappush
from math import isqrt
from promote import Promotion
from cut_sweep import spanning


class Frozen:
    def __init__(self,P):
        assert not P.queue
        self.P = P
        self.labels = {}
        self.lap = {}
        self.bad = set()

    def capture(self,v):
        if v not in self.labels:
            self.labels[v] = self.P.t[v]
            self.lap[v] = self.P.degree[v]*self.P.t[v]-self.P.rhs[v]

    def change(self,e,a):
        u,v,_ = self.P.arcs[e]
        self.capture(u)
        self.capture(v)
        inc = a*(self.labels[u]-self.labels[v])
        self.lap[u] += inc
        self.lap[v] -= inc
        for x in (u,v):
            if x!=self.P.root and self.labels[x]<=self.P.height and self.lap[x]<0:
                self.bad.add(x)
            else:
                self.bad.discard(x)

    def audit(self):
        t = [self.labels.get(i,x) for i,x in enumerate(self.P.t)]
        bad = set()
        for i,neighbors in enumerate(self.P.adj):
            lap = sum(self.P.w[e]*(t[i]-t[u]) for u,e in neighbors)
            assert lap==self.lap.get(i,self.P.degree[i]*self.P.t[i]-self.P.rhs[i])
            if t[i]<=self.P.height and i!=self.P.root and lap<0:
                bad.add(i)
        assert bad==self.bad


@dataclass
class BatchTrace:
    steps: int = 0
    joint: int = 0
    reads: int = 0
    incidence: int = 0
    builds: int = 0
    merges: int = 0
    waves: int = 0
    peak: int = 0
    stale: int = 0
    invalid: int = 0
    transfers: int = 0
    shrink_fail: int = 0
    growth_fail: int = 0
    boundary_fail: int = 0
    reason: str = ''


class Batch:
    """One static family over a group of leaves and the remaining graph as one block."""
    def __init__(self,A,vertices,level=0,base=None):
        self.vertices = vertices
        self.level = level
        P = A.P
        if base is None:
            idx = self.idx = {u:i for i,u in enumerate(vertices)}
            q = len(vertices)
            ids = sorted({e for v in vertices for e in A.touch[v]})
            self.ids = ids
            graph = [(idx.get(P.arcs[e][0],q),idx.get(P.arcs[e][1],q),A.h[e]) for e in ids]
            C = A.builder(q+1,graph,[z for _,_,z in graph])
            if A.quality is not None and 4*C.quality>A.quality:
                raise OverflowError('batch quality')
            d = [A.base.r[u] for u in vertices]
            d.append(-sum(d))
            self.r = C.targets(d)
            self.frozen = Frozen(A.labels)
            self.initial = {e:A.h[e] for e in ids}
            A.work.builds += 1
            A.work.incidence += len(ids)
        else:
            C = base
            ids = range(P.m)
            self.r = C.targets([P.K*P.T*((i==P.s)-(i==P.t)) for i in range(P.n)])
            self.initial = None
            self.ids = ids
        self.C = C
        self.dirty = {}
        self.stale = set()
        k = len(self.r)
        self.clock,self.shift,self.w,self.sq,self.length = ([0]*k for _ in range(5))
        self.heap = [[] for _ in range(k)]
        for i,e in enumerate(ids):
            path = C.inc[i]
            A.paths[e][self] = path
            for j,s in path:
                if base is not None:
                    self.r[j] -= s*A.h[e]
                self.w[j] += A.h[e]
                self.sq[j] += A.h[e]**2
                self.length[j] += 1
        self.origin = self.w.copy()
        for j in range(k):
            self.mark(j,P.J)

    def mark(self,j,J):
        if J*abs(self.r[j])>self.w[j]:
            self.dirty[j] = None
        else:
            self.dirty.pop(j,None)

    def update(self,e,path,old,new,J):
        if self.initial is not None:
            v = self.initial[e]
            if new*2<v or new>2*v:
                self.stale.add(e)
            else:
                self.stale.discard(e)
        for j,s in path:
            self.r[j] -= s*(new-old)
            self.w[j] += new-old
            self.sq[j] += new*new-old*old
            self.mark(j,J)

    def retire(self,A):
        delta = self.shift+[0]
        for j in reversed(range(len(self.r))):
            delta[j] += delta[self.C.parent[j]]
        if self.initial is None:
            for v in range(A.P.n):
                A.P.p[v] += delta[v]
        else:
            other = delta[len(self.vertices)]
            for v,i in self.idx.items():
                A.P.p[v] += delta[i]-other
        for e in self.ids:
            del A.paths[e][self]


class Engine:
    def __init__(self,P,C,work,height,scale,builder=spanning,quality=None):
        self.P,self.work = P,work
        self.builder,self.quality = builder,quality
        self.h = P.current()
        if min(self.h)<256*P.J:
            raise OverflowError('precision')
        self.paths = [dict() for _ in self.h]
        self.version = [0]*P.m
        self.touch = [[] for _ in range(P.n)]
        for e,(x,y,_) in enumerate(P.arcs):
            self.touch[x].append(e)
            self.touch[y].append(e)
        self.base = Batch(self,None,base=C)
        self.labels = Promotion(C,P.arcs,self.h,self.base.w.copy(),P.J,height,scale,anchor=P.s)
        self.stack = []
        self.seen = 0
        for e in range(P.m):
            self.arm(e)

    def arm(self,e):
        self.version[e] += 1
        d = sum(len(path) for path in self.paths[e].values())
        unit = 128*self.P.J*d*self.h[e]
        wait = (self.P.T**2+unit-1)//unit
        for g,path in self.paths[e].items():
            for j,_ in path:
                heap = g.heap[j]
                heappush(heap,(g.clock[j]+wait,e,self.version[e]))
                if len(heap)>2*g.length[j]+1:
                    heap[:] = [a for a in heap if a[2]==self.version[a[1]]]
                    heapify(heap)

    def value(self,e):
        x,y,_ = self.P.arcs[e]
        z = self.P.p[x]-self.P.p[y]+sum(g.shift[j]*s for g,path in self.paths[e].items() for j,s in path)
        return self.P.value(e,z)

    def read(self,e):
        z = self.value(e)
        h = self.h[e]
        if z<256*self.P.J:
            raise OverflowError('precision')
        self.labels.change(e,z-h)
        for g,path in self.paths[e].items():
            g.update(e,path,h,z,self.P.J)
        self.h[e] = z
        self.arm(e)
        self.work.reads += 1

    def insert(self):
        # Merge complete waves only. Every surviving prefix ended at a settlement.
        vertices = self.labels.arrivals[self.seen:]
        if not vertices:
            return False
        self.work.waves += 1
        self.seen += len(vertices)
        level = 0
        while self.stack and self.stack[-1].level==level:
            old = self.stack.pop()
            vertices.extend(old.vertices)
            old.retire(self)
            self.work.merges += 1
            level += 1
        batch = Batch(self,vertices,level)
        self.stack.append(batch)
        self.labels.frozen = [g.frozen for g in self.stack]
        self.work.peak = max(self.work.peak,len(self.stack))
        for e in batch.ids:
            self.read(e)
        return True

    def move(self,g):
        P = self.P
        j,_ = g.dirty.popitem()
        r,w,s = g.r[j],g.w[j],g.sq[j]
        if not w or P.moves>=P.max_steps:
            raise OverflowError('steps')
        assert P.J*abs(r)>w and 0<s<=w*w
        step = min(P.T**2//(4*(isqrt(s-1)+1)),P.T**2*abs(r)//(4*s))
        assert step>0
        g.shift[j] += step if r>0 else -step
        g.clock[j] += step
        g.mark(j,P.J)
        P.moves += 1
        self.work.steps += 1
        self.work.joint += int(g is not self.base)
        while g.heap[j] and g.heap[j][0][0]<=g.clock[j]:
            _,e,ver = heappop(g.heap[j])
            if self.version[e]==ver:
                self.read(e)

    def audit(self):
        from deficit import residual
        P = self.P
        d = residual(P.n,P.arcs,self.h,[P.K*P.T*((i==P.s)-(i==P.t)) for i in range(P.n)])
        assert self.base.C.targets(d)==self.base.r
        assert all(16*P.J*abs(self.value(e)-h)<=h for e,h in enumerate(self.h))
        seen = set()
        for g in self.stack:
            assert not seen.intersection(g.vertices)
            seen.update(g.vertices)
            z = [d[v] for v in g.vertices]
            assert g.C.targets(z+[-sum(z)])==g.r
            g.frozen.audit()
        assert seen==set(self.labels.arrivals[:self.seen])
        assert self.work.incidence<=2*P.m*max(1,self.work.waves.bit_length())


def phase(P,C,work,*,kernel_builder=spanning,beta=None,limit=None,audit=False,height=16,scale=4,reserve=False,transfer_depth=None):
    try:
        A = Engine(P,C,work,height,scale,kernel_builder,beta)
        while True:
            if audit:
                A.audit()
            g = next((g for g in [A.base]+A.stack if g.dirty),None)
            if g is not None:
                A.move(g)
                continue
            A.labels.settle(A.base.r)
            if audit:
                A.labels.audit(A.base.r)
            if A.insert():
                continue
            # The last boundary is certified by the current labels.
            work.invalid = sum(bool(g.frozen.bad) for g in A.stack[:-1])
            work.stale = sum(bool(g.stale) for g in A.stack)
            if transfer_depth is not None and any(g.C.width>transfer_depth for g in A.stack):
                raise OverflowError('batch depth')
            if work.invalid or work.stale:
                from reserve import rescue
                if not reserve or not rescue(A,transfer_depth):
                    raise OverflowError('stale certificate')
            for g in A.stack+[A.base]:
                g.retire(A)
            return P.current()
    except OverflowError as exc:
        work.reason = str(exc)
        return None
