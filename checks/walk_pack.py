"""Shared walk circuits. Integer batch sizes, quantized monotone prices."""
from collections import deque


def power(x):
    return 1 << (x-1).bit_length()


class Circuit:
    """Nodes are real edges, binary unions, or ordered concatenations."""
    def __init__(self, arcs):
        self.arcs = list(arcs)
        assert all(c > 0 for a,b,c in arcs)
        self.kind = ['edge']*len(arcs)
        self.end = [(a,b) for a,b,c in arcs]
        self.child = [()] * len(arcs)
        self.depth = [0]*len(arcs)
        self.memo = {}

    def gate(self, kind, i, j):
        assert kind in ('min', 'sum')
        if kind == 'min':
            if i == j:
                return i
            assert self.end[i] == self.end[j]
            i,j = sorted((i,j))
        else:
            assert self.end[i][1] == self.end[j][0]
        name = kind,i,j
        if name not in self.memo:
            self.memo[name] = len(self.kind)
            self.kind.append(kind)
            self.child.append((i,j))
            self.end.append((self.end[i][0],self.end[j][1]))
            self.depth.append(1+max(self.depth[i],self.depth[j]))
        return self.memo[name]

    def join(self, kind, seq):
        seq = list(seq)
        if not seq:
            return None
        while len(seq)>1:
            seq = [self.gate(kind,seq[i],seq[i+1]) if i+1<len(seq) else seq[i]
                   for i in range(0,len(seq),2)]
        return seq[0]


class Batch:
    def __init__(self, net, root, audit=False, *, params=None, carried=None):
        self.net, self.root, self.audit = net,root,audit
        size = len(net.kind)
        depth = max(net.depth)
        self.D = power(4*(depth+1))
        self.bits = self.D.bit_length()
        b = max(4,size,max(c for a,b,c in net.arcs)).bit_length()
        self.L = 4*(b+depth+1)
        self.limit = 1 << self.L
        self.den = power(8*size*self.limit)
        if params is not None:
            self.L,self.D,self.den = params
            self.bits = self.D.bit_length()
            self.limit = 1 << self.L
            assert self.D >= 4*(depth+1)
        self.upper = 1+self.L*self.den*sum(c for a,b,c in net.arcs)
        self.parent = [[] for _ in range(size)]
        self.price = []
        for v,ch in enumerate(net.child):
            for j in ch:
                self.parent[j].append(v)
            if ch:
                self.price.append(self.quote(v))
            else:
                previous = 0 if carried is None else carried[v]
                self.price.append(1 << (previous//(self.den*net.arcs[v][2])))
        self.used = [0]*size
        self.carried = carried
        self.charge = [0]*size
        self.stock = [[0,0] for _ in range(size)]
        self.frozen = [[0,0] for _ in range(size)]
        self.bought = [[0,0] for _ in range(size)]
        self.calls = self.conflicts = self.events = 0

    def quote(self, v):
        i,j = self.net.child[v]
        x,y = self.price[i],self.price[j]
        if self.net.kind[v]=='min':
            return min(x,y)
        unit = 1 << max(0,(x+y).bit_length()-self.bits)
        return min(self.limit, ((x+y+unit-1)//unit)*unit)

    def double(self, v):
        self.price[v] *= 2
        assert self.price[v] <= self.limit
        q = deque([v])
        while q:
            for p in self.parent[q.popleft()]:
                t = self.quote(p)
                if t > self.price[p]:
                    self.events += 1
                    self.price[p] = t
                    q.append(p)

    def take(self, v, want):
        self.calls += 1
        start = self.price[v]
        assert start < self.limit and want>0
        ch = self.net.child[v]
        if not ch:
            stride = self.den*self.net.arcs[v][2]
            before = self.used[v]+(0 if self.carried is None else self.carried[v])
            amt = min(want,stride-before%stride)
            self.used[v] += amt
            if (before+amt)%stride == 0:
                self.double(v)
            self.charge[v] += amt*start
        else:
            i,j = ch
            slots = 1 if self.net.kind[v]=='min' else 2
            amt = 0
            stock = self.stock[v]
            while amt < want and self.price[v] == start:
                if stock[0] and (slots == 1 or stock[1]):
                    n = min(want-amt,stock[0])
                    if slots == 2:
                        n = min(n,stock[1])
                        stock[1] -= n
                    stock[0] -= n
                    amt += n
                    self.charge[v] += n*start
                    continue
                slot = int(stock[0] > 0)
                k = slot if slots == 2 else int(self.price[i]>self.price[j])
                supplier = ch[k]
                rate = self.price[supplier]
                # Use the gate's own price to bound the number of full refills.
                request = 1+self.charge[v]//(self.D*start)
                other = self.price[ch[1-k]]
                n = self.take(supplier,request)
                if slots==2 and self.price[ch[1-k]]!=other:
                    self.conflicts += 1
                stock[slot] = n
                self.frozen[v][slot] = rate
                self.bought[v][k] += n
            self.used[v] += amt
        assert amt == want or self.price[v] > start
        return amt

    def run(self, ceiling=None):
        s,t = self.net.end[self.root]
        assert s != t
        m = len(self.net.arcs)
        if ceiling is None:
            ceiling = self.limit
        while self.price[self.root]<ceiling:
            self.take(self.root,self.upper)
            if self.audit:
                assert sum(self.charge[:m]) <= 2*self.charge[self.root]+self.den
                assert all(self.price[i]==self.quote(i) for i in range(m,len(self.price)))
                for v in range(m,len(self.price)):
                    outstanding = sum(n*p for n,p in zip(self.stock[v],self.frozen[v]))
                    assert outstanding <= 2*(self.limit+self.charge[v]//self.D)
                self.extract()
        return self.extract()

    def extract(self):
        # Send the requested amounts down using historic child receipts.
        y = [0]*len(self.used)
        y[self.root] = self.used[self.root]
        for v in range(len(y)-1,len(self.net.arcs)-1,-1):
            assert y[v]<=self.used[v]
            i,j = self.net.child[v]
            a = min(self.bought[v][0],y[v])
            b = y[v]-a if self.net.kind[v]=='min' else y[v]
            assert b<=self.bought[v][1] and (self.net.kind[v]=='min' or a==y[v])
            y[i] += a
            y[j] += b
        for e,(_,_,c) in enumerate(self.net.arcs):
            assert y[e]<=self.used[e]<=self.L*self.den*c
        return y[:len(self.net.arcs)],self.used[self.root],self.den*power(self.L)


def bounded_walks(arcs,s,t,hops):
    """Small-graph reference. Repeated squaring includes walks up to an upper power of two."""
    net = Circuit(arcs)
    rows = {}
    for e,key in enumerate(net.end):
        rows.setdefault(key,[]).append(e)
    limit = 1
    pairs = {key:net.join('min',group) for key,group in rows.items()}
    while limit<hops:
        more = {key:[v] for key,v in pairs.items()}
        out = {}
        for (a,b),v in pairs.items():
            out.setdefault(a,[]).append((b,v))
        for (a,b),v in pairs.items():
            for c,w in out.get(b,()):
                more.setdefault((a,c),[]).append(net.gate('sum',v,w))
        pairs = {key:net.join('min',group) for key,group in more.items()}
        limit *= 2
    return net,pairs.get((s,t))
