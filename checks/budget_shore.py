"""Threshold-preserving terminal contractions, with integral expansion."""
from collections import defaultdict
from heapq import heapify,heappush,heappop
from fractions import Fraction
from deficit import div,round_deficit
from local_reversal import solve as local
from shore import compress
from tight_tree import verify_transport


class Envelope:
    """Deletable fractional knapsack. Gains are scaled by a common dyadic denominator."""
    def __init__(self,rows):
        rows = sorted(rows,key=lambda r:Fraction(r[2],r[1]),reverse=True)
        self.k = 1<<max(0,len(rows)-1).bit_length()
        k = self.k
        self.width = [0]*(2*k)
        self.gain = [0]*(2*k)
        self.ids = {}
        for i,(u,h,c) in enumerate(rows,k):
            self.ids[u] = i
            self.width[i] = h
            self.gain[i] = c
        for i in range(k-1,0,-1):
            self.join(i)

    def join(self,i):
        self.width[i] = self.width[2*i]+self.width[2*i+1]
        self.gain[i] = self.gain[2*i]+self.gain[2*i+1]

    def remove(self,u):
        i = self.ids.pop(u,None)
        if i is not None:
            self.width[i] = self.gain[i] = 0
            while i>1:
                i //= 2
                self.join(i)

    def inverse(self,room,limit):
        """Largest integral budget giving at most room (capped by caller)."""
        if self.gain[1]<=room:
            return limit
        i,total = 1,0
        while i<self.k:
            i *= 2
            if self.gain[i]<=room:
                room -= self.gain[i]
                total += self.width[i]
                i += 1
        assert 0<=room<self.gain[i]
        return total+room*self.width[i]//self.gain[i]


def distances(n,g,t):
    pred = [[] for _ in range(n)]
    for u,v,c in g:
        pred[v].append(u)
    d = [n]*n
    d[t] = 0
    order = [t]
    for v in order:
        for u in pred[v]:
            if d[u]==n:
                d[u] = d[v]+1
                order.append(u)
    return d


def thresholds(n,g,s,t,B):
    """Input has positive capacities, no loops, no arcs into s or out of t."""
    assert B>=0
    d = distances(n,g,t)
    live = [u!=s and d[u]<n for u in range(n)]
    H = [0]*n
    external = [0]*n
    pred = [[] for _ in range(n)]
    items = [[] for _ in range(n)]
    out = [defaultdict(int) for _ in range(n)]
    for u,v,c in g:
        assert c>0 and u!=v and v!=s and u!=t
        out[u][v] += c
        if live[u] and d[u]==d[v]+1:
            H[u] += c
    # Even over arbitrary entry combinations, total input capacity limits
    # the mass an individual predecessor can ever receive.
    incoming = [0]*n
    for u,v,c in g:
        incoming[v] += c
    Q = 1<<(2*len(g)).bit_length()
    for u,row in enumerate(out):
        for v,c in row.items():
            if not live[u]:
                external[v] += c
            elif d[u]==d[v]+1:
                pred[v].append(u)
                if v!=t:
                    width = min(H[u],incoming[u])
                    if width:
                        items[v].append((u,width,(Q*c*width)//H[u]))
    bags = [Envelope(row) if row else None for row in items]

    def threshold(v):
        b = external[v]
        if b>H[v]:
            return H[v]
        if bags[v] is None:
            return B
        return min(B,b+bags[v].inverse(Q*(H[v]-b),B))

    # Prune in increasing order of first failure. Cascades inherit the
    # threshold at which they started, even if an individual score is lower.
    heap = [(threshold(v),v) for v in range(n) if live[v] and v!=t]
    heapify(heap)
    level = [B if ok else -1 for ok in live]
    while heap:
        a,u = heappop(heap)
        if a>=B:
            break
        if not live[u]:
            continue
        level[u] = a
        live[u] = False
        for v in pred[u]:
            if live[v]:
                heappush(heap,(a,v))
        for v,c in out[u].items():
            if live[v] and v!=t:
                external[v] += c
                if bags[v] is not None:
                    bags[v].remove(u)
                heappush(heap,(max(a,threshold(v)),v))
    return level,d,H


def components(n,g,t,B,level):
    """Build the component inclusion forest at all integer thresholds."""
    adj = [[] for _ in range(n)]
    entry,exitcap = [0]*n,[0]*n
    for u,v,c in g:
        adj[u].append((v,c))
        adj[v].append((u,c))
        entry[v] += c
        exitcap[u] += c
    groups = defaultdict(list)
    for u,a in enumerate(level):
        if u!=t and a>=0:
            groups[a].append(u)
    parent,size,root = [-1]*n,[1]*n,list(range(n))
    children = [[] for _ in range(n)]
    good = {}
    def find(i):
        while parent[i]!=i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for a in sorted(groups,reverse=True):
        for u in groups[a]:
            parent[u] = u
            for v,c in adj[u]:
                if parent[v]<0:
                    continue
                i,j = find(u),find(v)
                if i!=j:
                    children[u].append(root[j])
                    if size[i]<size[j]:
                        i,j = j,i
                    parent[j] = i
                    root[i] = u
                    size[i] += size[j]
                    entry[i] += entry[j]
                    exitcap[i] += exitcap[j]
                # Each arc that just became internal was counted at both ends.
                entry[i] -= c
                exitcap[i] -= c
        # No intermediate component inside a tie is a valid certificate.
        for i in {find(u) for u in groups[a]}:
            q = min(B,entry[i],exitcap[i])
            gate = q<min(B,entry[i])
            if q<=a and (not gate or size[i]>1):
                good[root[i]] = (q,gate)

    owner = [-1]*n
    chosen = {}
    stack = [(root[i],-1) for i in range(n) if parent[i]==i]
    while stack:
        u,k = stack.pop()
        if k<0 and u in good:
            k = u
            chosen[u] = good[u]
        owner[u] = k
        stack.extend((v,k) for v in children[u])
    return owner,chosen


def reduce_to_budget(n,g,s,t,B,stats=None):
    level,d,H = thresholds(n,g,s,t,B)
    owner,chosen = components(n,g,t,B,level)
    if not chosen:
        return n,g,s,t,None
    ids = {v:i for i,v in enumerate(u for u in range(n) if owner[u]<0)}
    h = len(ids)
    ports = {}
    small,index = [],[]
    for u,(q,gate) in chosen.items():
        if gate:
            assert q>0
            ports[u] = h
            small.append((h,ids[t],q))
            h += 1
    offset = len(small)
    routing = defaultdict(list)
    for i,(u,v,c) in enumerate(g):
        if owner[u]<0:
            dest = ids[v] if owner[v]<0 else ports.get(owner[v],ids[t])
            small.append((ids[u],dest,c))
            index.append(i)
        elif d[u]==d[v]+1:
            assert v==t or owner[u]==owner[v]
            routing[u].append(i)
    order = sorted(routing,key=lambda u:-d[u])

    def recover(flow):
        y = [0]*len(g)
        demand = [0]*n
        inputs = defaultdict(int)
        assert len(flow)==len(small)
        for i,z in zip(index,flow[offset:]):
            y[i] = z
            u,v,c = g[i]
            assert 0<=z<=c
            if owner[v]>=0:
                demand[v] += z
                inputs[owner[v]] += z
        assert all(z<=chosen[k][0] for k,z in inputs.items())
        demand[t] = -sum(demand)
        Q = 1<<(2*len(g)).bit_length()
        load = [max(0,a)*Q for a in demand]
        raw = []
        arcs = []
        origins = []
        clipped = 0
        for u in order:
            # Mass in excess of the forwarding capacity is clipped. Across
            # all vertices this loses at most one dyadic unit per item.
            clipped += max(0,load[u]-Q*H[u])
            load[u] = min(load[u],Q*H[u])
            for i in routing[u]:
                _,v,c = g[i]
                z = load[u]*c//H[u]
                raw.append(z)
                arcs.append(g[i])
                origins.append(i)
                load[v] += z
        assert 0<=clipped<=-demand[t]*Q-load[t]<Q
        if stats is not None:
            stats['clippings'] = stats.get('clippings',0)+int(clipped>0)
            stats['rounded'] = stats.get('rounded',0)+int(any(z%Q for z in raw))
        if any(demand):
            f = round_deficit(n,arcs,raw,Q,demand)
            assert div(n,arcs,f)==demand
            for i,z in zip(origins,f):
                y[i] = z
        return y
    if stats is not None:
        stats['components'] = stats.get('components',0)+len(chosen)
        stats['ports'] = stats.get('ports',0)+len(ports)
    return h,small,ids[s],ids[t],recover


def solve(n,g,s,t,*,rounds=1,both=True,post=False,stats=None,target=None,mode='pull'):
    """Exact flow and cut, or a feasible flow up to an optional target."""
    assert 0<=s<n and 0<=t<n and s!=t
    assert all(isinstance(c,int) and c>=0 for u,v,c in g)
    if stats is None:
        stats = {}
    orig = n,g,s,t
    ids = [i for i,(u,v,c) in enumerate(g) if c and u!=v and v!=s and u!=t]
    g = [g[i] for i in ids]
    upper = min(sum(c for u,v,c in g if u==s),sum(c for u,v,c in g if v==t))
    B = upper if target is None else min(upper,target)
    assert isinstance(B,int) and B>=0
    stats.update(clippings=0,ports=0,components=0,rounded=0,stages=[],bound=B)
    restore = []
    for _ in range(rounds):
        before = n
        for backward in range(1+int(both)):
            if backward:
                s,t = t,s
                g = [(v,u,c) for u,v,c in g]
            for step in range(1+int(post)):
                if step:
                    n,g,s,t,fn = compress(n,g,s,t)
                else:
                    n,g,s,t,fn = reduce_to_budget(n,g,s,t,B,stats)
                if fn is not None:
                    restore.append(fn)
                    stats['stages'].append((backward,step,n,len(g)))
            if backward:
                s,t = t,s
                g = [(v,u,c) for u,v,c in g]
        if n==before:
            break
    stats.update(vertices=n,edges=len(g))
    F,x,cut,log = local(n,g,s,t,stats=stats,mode=mode,acyclic=True,target=B)
    stats['phases'] = len(log)
    for recover in reversed(restore):
        x = recover(x)
    n,g,s,t = orig
    y = [0]*len(g)
    for i,z in zip(ids,x):
        y[i] = z
    if F==B<upper:
        assert all(0<=z<=c for (_,_,c),z in zip(g,y))
        assert div(n,g,y)==[F*((i==s)-(i==t)) for i in range(n)]
        return F,y,None
    ans = verify_transport(n,g,s,t,[z for f in y for z in (f,0)]+[F])
    assert ans is not None
    return ans
