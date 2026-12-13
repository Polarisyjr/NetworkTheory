"""M84-85. Delay weighted cut updates on a binary tree of changing DP tables."""
from collections import Counter,deque
from math import isqrt


class Gate:
    def __init__(self,D,entries,start,end,parent):
        self.parent = parent
        self.level = 0 if parent is None else parent.level+1
        self.left = self.right = None
        self.delay = {}
        self.mass = 0
        self.index = None
        if end-start==1:
            self.vertex,self.index = entries[start]
            i = self.index
            if self.vertex:
                D.vertices[i] = self
                self.bag = (i,)
            else:
                D.edges[i] = self
                self.bag = D.scope(i)
            self.depth = 1
        else:
            mid = (start+end)//2
            a = self.left = Gate(D,entries,start,mid,self)
            b = self.right = Gate(D,entries,mid,end,self)
            self.depth = 1+max(a.depth,b.depth)
        self.configure(D)

    def configure(self,D):
        if self.left is None:
            if not self.vertex:
                self.bag = D.scope(self.index)
            self.counts = Counter(self.bag)
        else:
            a,b = self.left,self.right
            self.counts = a.counts+b.counts
            self.bag = tuple(sorted(set(a.border+b.border)))
        self.border = tuple(u for u in self.bag if self.counts[u]<D.counts[u])
        # Counts for vertices no longer exposed will never matter above.
        self.counts = Counter({u:self.counts[u] for u in self.border})
        if len(self.bag)>D.limit:
            raise OverflowError('bag')
        assert len(self.bag)==len(set(self.bag))
        D.width = max(D.width,len(self.bag))
        def project(mask,bag):
            return sum(((mask>>self.bag.index(u))&1)<<j for j,u in enumerate(bag))
        self.choices = []
        for mask in range(1<<len(self.bag)):
            key = project(mask,self.border)
            if self.left is None:
                sign = mask if self.vertex else (mask&1)-(mask>>1)
                self.choices.append((key,sign,None))
            else:
                self.choices.append((key,project(mask,a.border),project(mask,b.border)))
        self.recompute(D)

    def recompute(self,D):
        assert not self.delay and not self.mass
        table = {}
        for key,x,y in self.choices:
            if self.left is not None:
                _,r,w,s,_,_ = self.left.table[x]
                _,q,u,t,_,_ = self.right.table[y]
                r,w,s = r+q,w+u,s+t
            elif self.vertex:
                r,w,s = D.demand[self.index]*x,0,0
            else:
                h,sign = D.factor(self.index)
                x *= sign
                r,w,s = -x*h,abs(x)*h,abs(x)*h*h
            row = D.P.J*r-w,r,w,s,x,y
            if key not in table or row[0]>table[key][0]:
                table[key] = row
        self.table = table

    def add(self,D,key,step):
        if not step:
            return
        _,_,w,_,x,_ = self.table[key]
        if self.left is None:
            i = self.index
            if self.vertex:
                D.p[i] += step*x
            else:
                D.receive(i,step,x,w)
            return
        self.delay[key] = self.delay.get(key,0)+step
        self.mass += step*w
        if self.mass*D.unit>=D.P.T**2:
            D.flushes += 1
            self.push(D)

    def push(self,D):
        if self.left is not None:
            for key,step in self.delay.items():
                x,y = self.table[key][-2:]
                self.left.add(D,x,step)
                self.right.add(D,y,step)
            self.delay.clear()
            self.mass = 0

    def flush(self,D):
        if self.left is not None:
            self.push(D)
            self.left.flush(D)
            self.right.flush(D)

    def expand(self,key,labels):
        x,y = self.table[key][-2:]
        if self.left is None:
            if self.vertex:
                labels[self.index] = x
        else:
            self.left.expand(x,labels)
            self.right.expand(y,labels)


class CutDP:
    def __init__(self,P,limit=12,order=None):
        self.P,self.limit = P,limit
        self.edges,self.vertices = [None]*P.m,[None]*P.n
        self.h = P.current()
        self.valid = min(self.h)>=256*P.J
        self.p = P.p.copy()
        self.z = [P.p[u]-P.p[v] for u,v,_ in P.arcs]
        self.demand = [P.K*P.T*((u==P.s)-(u==P.t)) for u in range(P.n)]
        self.counts = Counter(range(P.n))
        self.volume = [0]*P.m
        self.scheduled = [False]*P.m
        self.due = deque()
        self.width = self.reads = self.flushes = self.charge = 0
        entries = [(True,v) for v in range(P.n)]+[(False,e) for e in range(P.m)]
        for u,v,_ in P.arcs:
            assert u!=v
            self.counts.update((u,v))
        if order is None:
            order = sorted(entries,key=lambda z:z[1] if z[0] else min(P.arcs[z[1]][:2]))
        assert sorted(entries)==sorted(order)
        self.root = Gate(self,order,0,len(entries),None)
        self.unit = 128*P.J*self.root.depth
        assert not self.root.border

    def scope(self,i):
        return self.P.arcs[i][:2]

    def factor(self,i):
        return self.h[i],1

    def receive(self,i,step,x,w):
        self.z[i] += step*x
        self.volume[i] += step*w
        if not self.scheduled[i] and self.volume[i]*self.unit>=self.P.T**2:
            self.scheduled[i] = True
            self.due.append(i)

    def refresh(self,i):
        path = []
        node = self.edges[i]
        while node:
            path.append(node)
            node = node.parent
        for node in reversed(path):
            node.push(self)
        self.reads += 1
        self.h[i] = self.P.value(i,self.z[i])
        self.valid = self.valid and self.h[i]>=256*self.P.J
        self.volume[i] = 0
        self.scheduled[i] = False
        for node in path:
            node.recompute(self)

    def apply(self,step):
        self.charge += step*self.root.table[0][2]
        self.root.add(self,0,step)
        while self.due:
            self.refresh(self.due.popleft())
        T = self.P.T
        assert T*T*self.reads<=self.charge*self.unit
        assert T*T*self.flushes<=self.charge*self.unit*self.root.depth

    def finish(self):
        self.root.flush(self)
        while self.due:
            self.refresh(self.due.popleft())
        assert self.z==[self.p[u]-self.p[v] for u,v,_ in self.P.arcs]
        self.P.p = self.p[:self.P.n]


def run(D,audit=False):
    P = D.P
    T,J = P.T,P.J
    ref = P.p.copy()
    if min(D.h)<256*J:
        return None
    while D.root.table[0][0]>0:
        _,r,w,s,_,_ = D.root.table[0]
        if not w or P.moves>=P.max_steps:
            return None
        assert J*r>w and 0<s<=w*w
        step = min(T*T//(4*(isqrt(s-1)+1)),T*T*r//(4*s))
        assert step>0
        if audit:
            labels = [None]*len(D.vertices)
            D.root.expand(0,labels)
            ref = [z+step*x for z,x in zip(ref,labels)]
        P.moves += 1
        D.apply(step)
        if not D.valid:
            return None
        if audit:
            for e,(u,v,_) in enumerate(P.arcs):
                assert abs(P.value(e,ref[u]-ref[v])-D.h[e])*16*J<=D.h[e]
    out = D.h.copy()
    D.finish()
    if audit:
        assert ref==P.p
    return out


def weak(n,arcs,s,t,K,limit=12,quality=1,builder=None,audit=False):
    from harmonic import Potential
    from balance import repair,core
    from cut_sweep import spanning
    keep,cut = core(n,arcs,s,t)
    if keep is None:
        return 'cut',cut
    a = [arcs[i] for i in keep]
    P = Potential(n,a,s,t,K,16)
    try:
        D = CutDP(P,limit)
    except OverflowError:
        return 'open',None
    h = run(D,audit)
    if h is None:
        return 'open',None
    x = repair(n,a,s,t,K,quality,builder or spanning,h,h,P.T)
    if x is None:
        return 'open',None
    ans = [0]*len(arcs)
    for i,z in zip(keep,x):
        ans[i] = z
    return 'weak',ans
