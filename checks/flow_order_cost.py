"""Ordered one-sided correction. Capacities and prices are integer ticks."""
from heapq import heappush, heappop


class Slack:
    """Range minimum and range addition, initially on the row surplus."""
    def __init__(self, values):
        self.size = 1 << (len(values)-1).bit_length()
        self.lazy = [0]*(2*self.size)
        self.low = [0]*(2*self.size)
        self.low[self.size:self.size+len(values)] = values
        for i in reversed(range(1,self.size)):
            self.low[i] = min(self.low[2*i],self.low[2*i+1])

    def minimum(self,l,r,i=1,a=0,b=None):
        if b is None:
            b = self.size
        if l<=a and b<=r:
            return self.low[i]
        m = (a+b)//2
        children = []
        if l<m:
            children.append(self.minimum(l,r,2*i,a,m))
        if r>m:
            children.append(self.minimum(l,r,2*i+1,m,b))
        return self.lazy[i]+min(children)

    def add(self,l,r,delta,i=1,a=0,b=None):
        if b is None:
            b = self.size
        if l<=a and b<=r:
            self.low[i] += delta
            self.lazy[i] += delta
            return
        m = (a+b)//2
        if l<m:
            self.add(l,r,delta,2*i,a,m)
        if r>m:
            self.add(l,r,delta,2*i+1,m,b)
        self.low[i] = self.lazy[i]+min(self.low[2*i],self.low[2*i+1])


def ordered_cover(d,columns,k=2):
    """Each column is (first, past, capacity, unit price), with first < past.

    Returns a bad row or a feasible primal and dual row prices. Factor
    2*(1+1/k). d can have either sign. All numbers are integral.
    """
    n,m = len(d),len(columns)
    assert all(type(t) is int for t in d) and k>=1
    if not n:
        assert not m
        return None,[],[]
    start,end = [[] for _ in d],[[] for _ in range(n+1)]
    room = [0]*(n+1)
    for i,(l,r,c,p) in enumerate(columns):
        assert 0<=l<r<=n and type(c) is int and type(p) is int and min(c,p)>=0
        start[l].append(i)
        end[r].append(i)
        room[l] += c
        room[r] -= c
    total = 0
    for j in range(n):
        total += room[j]
        if total<d[j]:
            return j,None,None
    def deficits(x):
        diff = [0]*(n+1)
        for (l,r,c,p),t in zip(columns,x):
            diff[l] += t
            diff[r] -= t
        amt = 0
        out = []
        for i,v in enumerate(d):
            amt += diff[i]
            out.append(v-amt)
        return out

    x = [c if not p else 0 for l,r,c,p in columns]
    rank = [p for l,r,c,p in columns]
    rates = [0]*n
    batches = [[i for i,t in enumerate(x) if t]]
    while True:
        old = deficits(x)
        D = max(old)
        if D<=0:
            break
        threshold = (D*k)//(k+1)
        # Only newly activated columns change this round's initial deficits.
        heap = []
        tick = extra = 0
        batch = []
        stop = [0]*(n+1)
        pref = [0]
        for j in range(n):
            extra -= stop[j]
            for i in start[j]:
                if not x[i] and columns[i][2]:
                    heappush(heap,(tick+rank[i],i))
            prev = tick
            while old[j]-extra>threshold:
                t,i = heappop(heap)
                l,r,c,p = columns[i]
                if r<=j:
                    continue
                tick = t
                # Include all simultaneous events, even after covering the row.
                x[i] = c
                extra += c
                stop[r] += c
                batch.append(i)
                while heap and heap[0][0]==tick:
                    _,i = heappop(heap)
                    l,r,c,p = columns[i]
                    if r>j:
                        x[i] = c
                        extra += c
                        stop[r] += c
                        batch.append(i)
            rates[j] += tick-prev
            pref.append(tick)
        for i,(l,r,c,p) in enumerate(columns):
            rank[i] -= pref[r]-pref[l]
            assert c==0 or bool(x[i])==(rank[i]<=0)
        assert batch
        batches.append(batch)

    slack = Slack([-t for t in old])
    for batch in reversed(batches):
        for i in batch:
            l,r,c,p = columns[i]
            t = min(x[i],slack.minimum(l,r))
            x[i] -= t
            slack.add(l,r,-t)
    assert max(deficits(x))<=0
    return None,x,rates


def value(d,columns,prices):
    prefix = [0]
    for v in prices:
        prefix.append(prefix[-1]+v)
    return sum(a*y for a,y in zip(d,prices))-sum(
        c*max(prefix[r]-prefix[l]-p,0) for l,r,c,p in columns)


def price_step(n,edges,b,anchor,p,level,k=2):
    """Improve the dual for min 1/2 ||f-anchor||^2, D f=b, 0<=f<=u.
    All inputs except level are integers in a common grid. Return the
    price update, the primal prefix witness, and its dual lower bound.
    """
    ranks = {a:j for j,a in enumerate(sorted(set(level)))}
    h = len(ranks)
    order = [ranks[a] for a in level]
    d = [0]*h
    for j,t in zip(order,b):
        d[j] += t
    cols,who = [],[]
    z = []
    for i,((a,v,u),x) in enumerate(zip(edges,anchor)):
        t = x+p[a]-p[v]
        y = min(u,max(0,t))
        z.append(y)
        l,r = order[a],order[v]
        d[l] -= y
        d[r] += y
        if l==r:
            continue
        sign = 1 if l<r else -1
        c = u-y if sign>0 else y
        if not c:
            continue
        l,r = min(l,r),max(l,r)
        offset = abs(t-y)
        left = 0
        while left<c:
            right = min(c,max(1,2*left))
            cols.append((l,r,right-left,offset+left))
            who.append((i,sign))
            left = right
    for j in range(1,h):
        d[j] += d[j-1]
    assert d.pop()==0
    j,r,lam = ordered_cover(d,cols,k)
    if j is not None:
        return {a for a in range(n) if order[a]<=j},None,None,None
    price = [0]*h
    for j in reversed(range(h-1)):
        price[j] = price[j+1]+lam[j]
    for t,(i,s) in zip(r,who):
        z[i] += s*t
    return None,[price[j] for j in order],z,value(d,cols,lam)


def dual2(edges,b,anchor,p):
    """Twice the dual objective, and the current primal response."""
    val = 2*sum(i*j for i,j in zip(b,p))
    y = []
    for (a,v,u),x in zip(edges,anchor):
        price = p[a]-p[v]
        t = min(u,max(0,x+price))
        y.append(t)
        val += (t-x)**2-2*t*price
    return val,y


def cost_round(n,edges,b,c,num,den,penalty):
    """Hub Euler rounding for cost plus penalized L1 imbalance."""
    from deficit import residual
    assert den>0 and not den&(den-1)
    m = len(edges)
    ends = [(a,v) for a,v,u in edges]+[(i,n) for i in range(n)]
    x = list(num)+residual(n,edges,num,[t*den for t in b])
    def merit(y):
        return sum(a*t for a,t in zip(c,y))+penalty*sum(map(abs,y[m:]))
    while den>1:
        adj = [[] for _ in range(n+1)]
        for i,(a,v) in enumerate(ends):
            if x[i]%2:
                adj[a].append(i)
                adj[v].append(i)
        step = [0]*len(x)
        for root in range(n+1):
            a = root
            while adj[a]:
                i = adj[a].pop()
                if step[i]:
                    continue
                v,w = ends[i]
                step[i] = 1 if a==v else -1
                a = w if a==v else v
            assert a==root
        p,q = [[a+s*t for a,t in zip(x,step)] for s in (1,-1)]
        y = min(p,q,key=merit)
        assert merit(y)<=merit(x)
        den //= 2
        x = [a//2 for a in y]
        assert x[m:]==residual(n,edges,x[:m],[t*den for t in b])
        assert all(0<=a<=den*u for a,(_,_,u) in zip(x,edges))
    return x[:m]


def certified_cost(n,edges,b,c,T,den,p,penalty):
    """Accept only integer flows strictly within one unit of a dual bound."""
    from deficit import div
    anchor = [-T*w*den for w in c]
    val,y = dual2([(a,v,u*den) for a,v,u in edges],[a*den for a in b],anchor,p)
    bound = val-sum(x*x for x in anchor)-sum((u*den)**2 for a,v,u in edges)
    sol = cost_round(n,edges,b,c,y,den,penalty)
    cost = sum(w*x for w,x in zip(c,sol))
    if div(n,edges,sol)==b and 2*T*den*den*(cost-1)<bound:
        return sol
    return None
