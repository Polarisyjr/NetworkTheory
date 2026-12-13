"""Online compressed augmentations and a decremental DAG of budget states."""
from collections import deque
from deficit import div,round_deficit
from walk_pack import Circuit,power
from walk_trees import shortest
from walk_forest import Forest


class Lazy(Circuit):
    """Immutable concatenations. No reverse price updates; replay the exact
    flow once from an external demand on each offered root.
    """
    def __init__(self,arcs,h,depth,audit=False,*,bits=None):
        super().__init__(arcs)
        self.audit = audit
        self.m = len(arcs)
        self.L = 4*(sum(c for a,b,c in arcs).bit_length()+1)
        if bits is not None:
            self.L = bits
        self.H = 1<<self.L
        self.den = power(h+1)
        self.bound = depth
        self.D = 4*(self.L+1)*(depth+1)
        self.prices = [1]*self.m
        self.minimum = [c for a,b,c in arcs]
        self.seen = [0]*self.m
        self.sent = [0]*self.m
        self.demand = [0]*self.m
        self.value = self.pushes = self.events = self.sends = 0
        self.hops = [1]*self.m
        self.expanded = self.bill = 0

    def gate(self,kind,i,j):
        assert kind=='sum'
        g = super().gate(kind,i,j)
        if g==len(self.minimum):
            assert self.depth[g]<=self.bound
            self.minimum.append(min(self.minimum[i],self.minimum[j]))
            self.hops.append(self.hops[i]+self.hops[j])
            self.seen.append(0)
            self.sent.append(0)
            self.demand.append(0)
        return g

    def replay(self):
        y = self.demand.copy()
        for v in range(len(y)-1,self.m-1,-1):
            a,b = self.child[v]
            y[a] += y[v]
            y[b] += y[v]
        return y

    def inspect(self,y):
        for i,x in enumerate(y):
            assert self.seen[i]<=x
            assert (self.D-self.bound)*x<=self.D*self.seen[i]
        real = []
        for i,(_,_,c) in enumerate(self.arcs):
            p = 1 << (y[i]//(self.den*c))
            assert self.prices[i]<=p<=2*self.prices[i]
            assert y[i]<=(self.L+2)*self.den*c
            real.append(p)
        return real

    def push(self,g,base):
        num = self.minimum[g]
        if self.audit:
            before = self.replay()
            real = self.inspect(before)
        self.value += num
        self.pushes += 1
        self.expanded += self.hops[g]
        self.demand[g] += num
        stack, changed = [(g,num)],[]
        while stack:
            v,e = stack.pop()
            self.seen[v] += e
            if v<self.m:
                p = 1 << (self.seen[v]//(self.den*self.minimum[v]))
                if p>self.prices[v]:
                    self.prices[v] = p
                    changed.append(v)
                    self.events += 1
                continue
            pending = self.seen[v]-self.sent[v]
            if self.D*pending >= self.seen[v]:
                self.sends += 1
                self.sent[v] = self.seen[v]
                a,b = self.child[v]
                stack.extend(((a,pending),(b,pending)))
        if self.audit:
            after = self.replay()
            current = self.inspect(after)
            cost = 0
            for i,(_,_,c) in enumerate(self.arcs):
                amt = after[i]-before[i]
                assert 0<=amt<=self.den*c
                cost += real[i]*amt
            assert cost<=6*base*num
            self.bill += cost
            assert self.den*sum(c*(p-1) for (_,_,c),p in zip(self.arcs,current))<=2*self.bill
        return changed


class Layered:
    """State (i,v) has potential 2*dist[v]+base*i/h. A chosen successor can
    only disappear: each edge price is nondecreasing within and across phases.
    """
    def __init__(self, net, dist, s, t, h):
        self.net = net
        n = len(dist)
        self.start = s
        self.best = h*n+s
        self.n = n
        self.stop = N = (h+1)*n
        self.base = a = dist[t]
        self.forest = Forest(net,N+1)
        self.out = [[] for _ in range(N+1)]
        self.rev = [[] for _ in range(N+1)]
        self.watch = [[] for _ in net.arcs]
        self.cursor = [0]*(N+1)
        self.live = [False]*(N+1)
        self.live[N] = True
        self.edits = 0
        for i in range(h+1):
            self.out[i*n+t].append((N,None,0))
        for e,(u,v,_) in enumerate(net.arcs):
            if u==t or dist[u] is None or v==s:
                continue
            # Keep just the first affordable jump for each future dyadic price.
            # Each jump remains valid up to its actual threshold.
            gap = 2*(dist[v]-dist[u])
            price = net.prices[e]
            while price<=gap+a:
                jump = max(0,((price-gap)*h+a-1)//a)
                cap = gap+jump*a//h
                for i in range(h+1-jump):
                    x,y = i*n+u,(i+jump)*n+v
                    self.out[x].append((y,e,cap))
                    self.rev[y].append(x)
                    self.watch[e].append((cap,x))
                price = 1<<cap.bit_length()
        for counts in self.watch:
            counts.sort(reverse=True)
        order = sorted((v for v in range(n) if dist[v] is not None),
                       key=lambda v:-dist[v])
        for i in range(h,-1,-1):
            for v in order:
                self.choose(i*n+v)
        assert self.live[self.start]

    def choose(self,x):
        row = self.out[x]
        k = self.cursor[x]
        while k<len(row):
            y,e,cap = row[k]
            if self.live[y] and (e is None or self.net.prices[e]<=cap):
                self.cursor[x] = k
                self.forest.move(x,y,e)
                self.edits += 1
                self.live[x] = True
                return True
            k += 1
        self.cursor[x] = k
        if self.live[x]:
            self.live[x] = False
            self.forest.move(x,None,None)
            self.edits += 1
        return False

    def update(self,events):
        queue = deque()
        for e in events:
            row = self.watch[e]
            while row and row[-1][0]<self.net.prices[e]:
                queue.append(row.pop()[1])
        while queue:
            x = queue.popleft()
            if not self.live[x]:
                continue
            y,e,cap = self.out[x][self.cursor[x]]
            if not self.live[y] or (e is not None and self.net.prices[e]>cap):
                if not self.choose(x):
                    queue.extend(self.rev[x])

    def exhaust(self):
        net = self.net
        while self.live[self.start]:
            while not self.live[self.best]:
                self.best -= self.n
            g = self.forest.path(self.best)
            assert g is not None
            events = net.push(g,self.base)
            self.update(events)


def fraction(n,arcs,s,t,h=2,audit=False):
    assert h>=1
    N = (h+1)*n+1
    net = Lazy(arcs,h,2*(2*N).bit_length()+4,audit)
    phases = moves = slow = 0
    while True:
        dist,_ = shortest(n,arcs,s,net.prices)
        if dist[t] is None or 4*dist[t]>=net.H:
            break
        if phases and 2*dist[t]<=3*last:
            slow += 1
        last = dist[t]
        layer = Layered(net,dist,s,t,h)
        layer.exhaust()
        moves += layer.edits
        phases += 1
    y = net.replay()[:len(arcs)]
    z = net.den*power(net.L+2)
    assert all(0<=x<=z*c for x,(_,_,c) in zip(y,arcs))
    assert div(n,arcs,y)==[net.value*((i==s)-(i==t)) for i in range(n)]
    stats = (phases,slow,net.pushes,moves,len(net.kind),max(net.depth,default=0),
             net.events,net.expanded,net.sends)
    return y,net.value,z,stats


def exact(n,arcs,s,t,h=2,audit=False):
    x = [0]*len(arcs)
    value,records = 0,[]
    while True:
        res,refs = [],[]
        for i,(a,b,c) in enumerate(arcs):
            if x[i]<c:
                res.append((a,b,c-x[i]))
                refs.append((i,1))
            if x[i]:
                res.append((b,a,x[i]))
                refs.append((i,-1))
        y,f,z,stats = fraction(n,res,s,t,h,audit)
        if not f:
            d,_ = shortest(n,res,s,[1]*len(res))
            side = {v for v,r in enumerate(d) if r is not None}
            assert t not in side and sum(c for a,b,c in arcs if a in side and b not in side)==value
            return value,x,side,records
        wanted = (f+z-1)//z
        demand = [0]*n
        demand[s],demand[t] = wanted,-wanted
        add = round_deficit(n,res,y,z,demand)
        assert div(n,res,add)==demand
        for v,(i,sign) in zip(add,refs):
            x[i] += sign*v
        value += wanted
        assert all(0<=r<=c for r,(_,_,c) in zip(x,arcs))
        assert div(n,arcs,x)==[value*((i==s)-(i==t)) for i in range(n)]
        records.append(stats)
