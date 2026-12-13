"""Exact bounded price updates. Arc tuples are (tail, head, capacity, length).
Auxiliary source and sink have indices n and n+1. See multi_price.md.
"""
from heapq import heappop, heappush
from collections import defaultdict
from price_series import elimination, series_block


class Knots:
    """Right derivative = -neg + prefix mass. All keys are offset lazily."""
    def __init__(self):
        self.heap = {1: [], -1: []}
        self.weights = {}
        self.neg = self.total = self.offset = self.size = 0

    def add(self, pos, amount):
        if not amount:
            return
        key = pos-self.offset
        if key not in self.weights:
            self.weights[key] = 0
            for sign in (1,-1):
                heappush(self.heap[sign], sign*key)
        self.weights[key] += amount
        self.total += amount

    def meld(self, other):
        if self.size < other.size:
            return other.meld(self)
        for key,w in other.weights.items():
            self.add(key+other.offset,w)
        self.neg += other.neg
        self.size += other.size
        return self

    def end(self, sign):
        h = self.heap[sign]
        while sign*h[0] not in self.weights:
            heappop(h)
        return sign*h[0]+self.offset

    def trim(self, sign, amount, default):
        assert 0<=amount<=self.total
        pos = default
        while amount:
            pos = self.end(sign)
            key = pos-self.offset
            take = min(amount,self.weights[key])
            amount -= take
            self.total -= take
            self.weights[key] -= take
            if not self.weights[key]:
                del self.weights[key]
        return pos

    def send(self, sign, cap, length, R):
        # sign=+1 for parent -> child, -1 for child -> parent.
        cut = self.neg if sign==1 else self.total-self.neg
        a = self.trim(sign,cut,0 if sign==1 else R)
        if self.total<cap:
            b = R if sign==1 else 0
        else:
            self.trim(-sign,self.total-cap,None)
            b = self.end(-sign)
        self.offset += sign*length
        bound = R if sign==1 else 0
        excess = 0
        while self.total and sign*(self.end(-sign)-bound)>0:
            w = self.weights[self.end(-sign)-self.offset]
            excess += w
            self.trim(-sign,w,None)
        self.add(bound,excess)
        self.neg = 0 if sign==1 else self.total
        return (a,b) if sign==1 else (b,a)


def tree_block(S,T,edges,R):
    """Tree after deleting S,T. Choose labels, then recover tight flows."""
    adj,unary = defaultdict(list),defaultdict(list)
    for i,(u,v,c,w) in enumerate(edges):
        if u==S or v==T:
            unary[v if u==S else u].append(i)
        else:
            adj[u].append((v,i))
            adj[v].append((u,i))
    root = next(iter(unary or adj))
    parent = {root:None}
    order = [root]
    for u in order:
        for v,i in adj[u]:
            if v!=parent[u]:
                assert v not in parent
                parent[v] = u
                order.append(v)

    bounds,bags = {},{}
    for u in reversed(order):
        bag = Knots()
        bag.size = 1+len(unary[u])
        for i in unary[u]:
            a,b,c,w = edges[i]
            if a==S:
                bag.add(max(0,R-w),c)
                bag.neg += c
            else:
                bag.add(min(R,w),c)
        for v,i in adj[u]:
            if v!=parent[u]:
                a,b,c,w = edges[i]
                child = bags.pop(v)
                bounds[v] = child.send(1 if a==u else -1,c,w,R)
                bag = bag.meld(child)
        bags[u] = bag
    y = {S:R,T:0,root:bag.trim(1,bag.neg,0)}
    for u in order:
        for v,i in adj[u]:
            if v!=parent[u]:
                a,b,c,w = edges[i]
                lo,hi = bounds[v]
                y[v] = min(hi,max(lo,y[u]+(-w if a==u else w)))

    # Sum signed outflows to children and terminals. A child's interval
    # gives the exact admissible signed inflow from its parent.
    def interval(i,tail):
        a,b,c,w = edges[i]
        z = y[a]-y[b]-w
        lo,hi = c*int(z>0),c*int(z>=0)
        return (lo,hi) if a==tail else (-hi,-lo)

    spans,items = {},{}
    for u in reversed(order):
        row = [(None,i,*interval(i,u)) for i in unary[u]]
        for v,i in adj[u]:
            if v==parent[u]:
                continue
            lo,hi = interval(i,u)
            left,right = spans[v]
            row.append((v,i,max(lo,left),min(hi,right)))
        assert all(l<=h for _,_,l,h in row)
        items[u] = row
        spans[u] = sum(z[2] for z in row),sum(z[3] for z in row)
    flow = [0]*len(edges)
    need = {root:0}
    for u in order:
        lo,hi = spans[u]
        assert lo<=need[u]<=hi
        extra = need[u]-lo
        for v,i,l,h in items[u]:
            z = min(h,l+extra)
            extra -= z-l
            flow[i] = z if edges[i][0]==u else -z
            if v is not None:
                need[v] = z
        assert not extra
    return y,flow


def shortest(start,adj):
    dist = {start:0}
    pred = {}
    queue = [(0,start)]
    while queue:
        d,u = heappop(queue)
        if d!=dist[u]:
            continue
        for v,w,i in adj.get(u,()):
            assert w>=0
            if v not in dist or d+w<dist[v]:
                dist[v] = d+w
                pred[v] = u,i
                heappush(queue,(d+w,v))
    return dist,pred


def small_block(S,T,edges,R,k):
    """At most k augmentations. None means the budget was insufficient."""
    y = {v:0 for e in edges for v in e[:2]}
    y[S] = y[T] = 0
    flow = [0]*len(edges)
    for iteration in range(k+1):
        adj = defaultdict(list)
        for i,(u,v,c,w) in enumerate(edges):
            z = w-y[u]+y[v]
            if flow[i]<c:
                adj[u].append((v,z,i))
            if flow[i]:
                adj[v].append((u,-z,i))
        dist,pred = shortest(S,adj)
        gap = R-y[S]
        step = min(gap,dist.get(T,gap))
        for v,d in dist.items():
            y[v] += max(0,step-d)
        if step==gap:
            return y,flow
        if iteration==k:
            return None
        path = []
        v = T
        while v!=S:
            u,i = pred[v]
            path.append((i,1 if edges[i][0]==u else -1))
            v = u
        z = min(edges[i][2]-flow[i] if sign==1 else flow[i] for i,sign in path)
        assert z>0
        for i,sign in path:
            flow[i] += sign*z


class Blocks:
    def __init__(self,n):
        self.parent = list(range(n))
        self.size = [1]*n
        self.inputs = [0]*n
        self.outputs = [0]*n
        self.rank = [0]*n

    def find(self,v):
        while v!=self.parent[v]:
            self.parent[v] = self.parent[self.parent[v]]
            v = self.parent[v]
        return v

    def insert(self,u,v,c,w):
        S = len(self.parent)
        if u==S and v==S+1:
            return None
        if u==S:
            a = self.find(v)
            self.inputs[a] += c
        elif v==S+1:
            a = self.find(u)
            self.outputs[a] += c
        else:
            a,b = self.find(u),self.find(v)
            if a==b:
                self.rank[a] += 1
            else:
                if self.size[a]<self.size[b]:
                    a,b = b,a
                self.parent[b] = a
                for values in (self.size,self.inputs,self.outputs,self.rank):
                    values[a] += values[b]
        return a


def prepare(n,edges,limit,k):
    """Price only arcs lying on a walk shorter than the trial radius."""
    S,T = n,n+1
    adj,rev = defaultdict(list),defaultdict(list)
    for i,(u,v,c,w) in enumerate(edges):
        assert u!=v and v!=S and u!=T and c>0 and w>=0
        adj[u].append((v,w,i))
        rev[v].append((u,w,i))
    L = shortest(S,adj)[0]
    H = shortest(T,rev)[0]
    keys = sorted((L[u]+w+H[v],i) for i,(u,v,c,w) in enumerate(edges)
                  if u in L and v in H and L[u]+w+H[v]<limit)
    blocks = Blocks(n)
    R = limit
    for z,i in keys:
        a = blocks.insert(*edges[i])
        if a is not None and blocks.rank[a] and min(blocks.inputs[a],blocks.outputs[a])>k:
            R = z
            break
    return L,H,keys,R


def certify(n,edges,R,y,flow):
    """Check on all arcs, including inactive ones."""
    assert y[n:]==[R,0] and all(0<=z<=R for z in y)
    assert len(flow)==len(edges)
    div = [0]*(n+2)
    cost = penalty = 0
    for (u,v,c,w),f in zip(edges,flow):
        assert 0<=f<=c
        div[u] += f
        div[v] -= f
        cost += w*f
        penalty += c*max(0,y[u]-y[v]-w)
    assert not any(div[:n]) and div[n]==-div[n+1]
    assert R*div[n]-cost==penalty
    return div[n],penalty


def bounded(n,edges,R,k,prep=None,sp=False):
    S,T = n,n+1
    L,H,keys,_ = prep if prep is not None else prepare(n,edges,R,k)
    active = [i for z,i in keys if z<R]
    blocks = Blocks(n)
    for i in active:
        blocks.insert(*edges[i])
    groups = defaultdict(list)
    y = [0]*n+[R,0]
    flow = [0]*len(edges)
    for i in active:
        u,v,c,w = edges[i]
        if u==S and v==T:
            flow[i] = c
        else:
            groups[blocks.find(v if u==S else u)].append(i)
    for a,ids in groups.items():
        g = [edges[i] for i in ids]
        order = elimination(S,T,g) if sp and blocks.rank[a] else None
        if order is not None:
            labels,values = series_block(S,T,g,R,order)
        elif blocks.rank[a]:
            result = small_block(S,T,g,R,k)
            if result is None:
                return None
            labels,values = result
        else:
            labels,values = tree_block(S,T,g,R)
        for v,t in labels.items():
            y[v] = t
        for i,f in zip(ids,values):
            flow[i] = f
    for v in range(n):
        upper = max(0,R-L.get(v,R))
        y[v] = min(upper,max(y[v],H.get(v,R)))
    certify(n,edges,R,y,flow)
    return y,flow


def augment(n,res,b,pin):
    S,T = n,n+1
    sites = [(S,v,z,0) if z>0 else (v,T,-z,0) for v,z in enumerate(b) if z]
    if not pin:
        return res+sites,None
    mapping = [S if z>0 else T if z<0 else v for v,z in enumerate(b)]
    reduced,ids = [],[]
    for i,(u,v,c,w) in enumerate(res):
        a,j = mapping[u],mapping[v]
        if a!=T and j!=S and a!=j:
            reduced.append((a,j,c,w))
            ids.append(i)
    return reduced,(mapping,ids,sites)


def lift(n,res,info,y,flow):
    mapping,ids,sites = info
    loads = [0]*n
    out = [0]*len(res)
    for i,f in zip(ids,flow):
        u,v,_,_ = res[i]
        loads[u] += f
        loads[v] -= f
        out[i] = f
    for u,v,c,_ in sites:
        z = loads[v] if u==n else -loads[u]
        if not 0<=z<=c:
            return None
        out.append(z)
    return [y[a] for a in mapping]+y[n:],out


def series_radius(n,edges,prep,k,limit):
    """Largest odd radius under the monotone structural condition."""
    keys = prep[2]
    def good(R):
        blocks = Blocks(n)
        groups = defaultdict(list)
        for z,i in keys:
            if z>=R:
                break
            blocks.insert(*edges[i])
        for z,i in keys:
            if z>=R:
                break
            u,v,c,w = edges[i]
            if u==n and v==n+1:
                continue
            a = blocks.find(v if u==n else u)
            if blocks.rank[a] and min(blocks.inputs[a],blocks.outputs[a])>k:
                groups[a].append(edges[i])
        return all(elimination(n,n+1,g) is not None for g in groups.values())

    values = sorted({z for z,i in keys})
    lo,hi = 0,len(values)
    while lo<hi:
        j = (lo+hi)//2
        if good(values[j]+1):
            lo = j+1
        else:
            hi = j
    return limit if lo==len(values) else values[lo]-1


def multi_step(n,edges,x,b,price,budget,delta,k,sp=False):
    """Try free and pinned terminals. Accept only full-graph certificates."""
    assert k>=1 and sum(b)==0
    d = sum(max(0,z) for z in b)
    res,origin = [],[]
    for i,((u,v,w),f,c) in enumerate(zip(edges,x,price)):
        if u==v:
            continue
        if f<w:
            res.append((u,v,w-f,2*c))
            origin.append((i,1))
        if f:
            res.append((v,u,f,-2*c))
            origin.append((i,-1))
    full,_ = augment(n,res,b,False)
    best = None
    limit = 2*budget+1
    for pin in (False,True):
        arcs,info = augment(n,res,b,pin)
        prep = prepare(n,arcs,limit,k)
        assert prep[0][n+1]==2*delta
        safe = prep[-1] if prep[-1]==limit else prep[-1]-1
        if sp and safe<limit:
            safe = series_radius(n,arcs,prep,k,limit)
        for R in dict.fromkeys((limit,safe)):
            if R<=2*delta:
                continue
            sol = bounded(n,arcs,R,k,prep,sp)
            if sol is None:
                assert R>safe
                continue
            if pin:
                sol = lift(n,res,info,*sol)
                if sol is None:
                    continue
            y,flow = sol
            F,penalty = certify(n,full,R,y,flow)
            assert R%2 and 1<=F<=d
            # Floor at a half-integer optimum. The same partial flow is
            # complementary and the new minimum defect is exactly d-F.
            proposal = [a//2 for a in y[:n]]
            gain = (d*R-penalty-(d-F))//2
            assert gain>=d*delta and (R<limit or F==d)
            if best is None or (gain,F)>best[:2]:
                point = list(x)
                for (i,sign),f in zip(origin,flow):
                    point[i] += sign*f
                best = gain,F,proposal,point
            break
        if best and best[1]==d:
            break
    if best is not None:
        gain,F,y,point = best
        return y,gain,F,point
