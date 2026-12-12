"""Directed maximum flow by exact boundary cuts and terminal exchanges.

No inner flow solver. Factor tables index subsets in little-endian order.
See cut_factors.md for the proof, including the simultaneous exchange rule.
"""
from collections import defaultdict
from heapq import heappop, heappush
from typing import NamedTuple

from tight_tree import verify_transport


def sums(values):
    result = [0]
    for v in values:
        result += [a+v for a in result]
    return result


class Factor(NamedTuple):
    ports: tuple
    table: list
    op: object


def leaf(i,e):
    u,v,c = e
    return Factor((u,v),[0,c,0,0],i)


def project(f,ports):
    if f.ports==ports:
        return f.table
    weights = dict(zip(f.ports,(1<<i for i in range(len(f.ports)))))
    assert weights.keys()<=set(ports)
    return [f.table[i] for i in sums([weights.get(u,0) for u in ports])]


def merge(f,g):
    ports = tuple(sorted(set(f.ports).union(g.ports)))
    table = [x+y for x,y in zip(project(f,ports),project(g,ports))]
    return Factor(ports,table,(f,g))


def forget(f,v):
    if v not in f.ports:
        return f
    ports = tuple(u for u in f.ports if u!=v)
    a = project(f,ports+(v,))
    h = len(a)//2
    return Factor(ports,[min(a[i],a[i+h]) for i in range(h)],(f,))


def split(f,g,b):
    """Split prescribed divergence b over two tables on the same ports."""
    d = sums(b)
    assert sum(b)==0 and all(x<=y+z for x,y,z in zip(d,f,g))
    left,right = [],[]
    for v in reversed(b):
        h = len(f)//2
        lo = max(d[i]+v-f[i]-g[i+h] for i in range(h))
        hi = min(f[i+h]+g[i]-d[i] for i in range(h))
        assert lo<=hi
        x = min(hi,max(lo,0))
        y = v-x
        left.append(x)
        right.append(y)
        f = [min(f[i],f[i+h]-x) for i in range(h)]
        g = [min(g[i],g[i+h]-y) for i in range(h)]
        d = d[:h]
    assert f==g==[0]
    return left[::-1],right[::-1]


def recover(factors,balances,m,scale=1):
    result = [0]*m
    stack = list(zip(factors,balances))
    while stack:
        f,b = stack.pop()
        if f.op is None:
            assert not any(b)
        elif isinstance(f.op,int):
            assert b[0]==-b[1] and 0<=b[0]<=scale*f.table[1]
            result[f.op] = b[0]
        elif len(f.op)==1:
            g, = f.op
            labels = dict(zip(f.ports,b))
            stack.append((g,[labels.get(v,0) for v in g.ports]))
        else:
            g,h = f.op
            x,y = split([scale*v for v in project(g,f.ports)],
                        [scale*v for v in project(h,f.ports)],b)
            for child,z in ((g,x),(h,y)):
                labels = dict(zip(f.ports,z))
                stack.append((child,[labels[v] for v in child.ports]))
    return result


def schedule(n,edges,width,skip,order=None):
    """Greedy minimum degree or supplied order, stopping at the width cap."""
    adj = [set() for _ in range(n)]
    for i,(u,v,c) in enumerate(edges):
        if c and u!=v and i not in skip:
            adj[u].add(v)
            adj[v].add(u)
    heap = []
    if order is None:
        for v in range(n):
            heappush(heap,(len(adj[v]),v))
    else:
        assert len(order)==n and sorted(order)==list(range(n))
    out = []
    while len(out)<n:
        if order is None:
            degree,v = heappop(heap)
            if adj[v] is None or len(adj[v])!=degree:
                continue
        else:
            v = order[len(out)]
        if len(adj[v])>width:
            break
        nbr = sorted(adj[v])
        out.append((v,nbr))
        adj[v] = None
        for u in nbr:
            adj[u].remove(v)
            adj[u].update(w for w in nbr if u!=w)
            if order is None:
                heappush(heap,(len(adj[u]),u))
    return out


def compress(n,edges,s,t,width,skip,order,stats):
    """Cut marked paths of the elimination forest at branching points."""
    steps = schedule(n,edges,width,skip,order)
    pos = [n]*n
    for i,(v,_) in enumerate(steps):
        pos[v] = i
    pieces = []
    local = defaultdict(list)
    marked = {s,t}
    for i,e in enumerate(edges):
        u,v,c = e
        if not c or u==v:
            continue
        if i in skip or min(pos[u],pos[v])==n:
            pieces.append(leaf(i,e))
            marked.update((u,v))
        else:
            local[min((u,v),key=pos.__getitem__)].append(leaf(i,e))
    children = defaultdict(list)

    def emit(f):
        # A one-port or closed piece can always use the all-zero flow.
        if f is not None and len(f.ports)>1:
            pieces.append(f)

    cells = 0
    for v,nbr in steps:
        live = [(f,front) for f,front in children[v] if front]
        rest = local[v]+[f for f,front in children[v] if not front]
        front = set()
        if v in marked or len(live)>1:
            for f,old in live:
                emit(f)
                # Only the upward interface has to be retained here.
                front.update(set(f.ports).intersection([v]+nbr))
            if v in marked:
                front.add(v)
        elif live:
            f,front = live[0]
            rest.append(f)
        bag = tuple([v]+nbr)
        f = Factor(bag,[0]*(1<<len(bag)),None)
        for g in rest:
            f = merge(f,g)
            cells += len(f.table)
        if v not in front:
            f = forget(f,v)
            if not f.ports:
                continue
        if not nbr:
            emit(f)
            continue
        p = min(nbr,key=pos.__getitem__)
        if pos[p]==n:
            emit(f)
        else:
            children[p].append((f,front))
    stats.update(eliminated=len(steps),pieces=len(pieces),cells=cells,
                 width=max((len(nb) for _,nb in steps),default=0),
                 ports=max((len(f.ports) for f in pieces),default=0))
    return pieces


def exchanges(f,b):
    slack = [z-x for z,x in zip(f.table,sums(b))]
    assert min(slack)==0 and sum(b)==0
    for i,u in enumerate(f.ports):
        for j,v in enumerate(f.ports):
            if i==j:
                continue
            cap = min(z for a,z in enumerate(slack) if a>>i&1 and not a>>j&1)
            if cap:
                yield u,v,cap,i,j


def path(adj,s,t,scale):
    """Use dyadic reciprocal lengths, or minimum hops when scale is zero."""
    dist,pred = {s:0},{}
    queue = [(0,s)]
    while queue:
        d,u = heappop(queue)
        if d!=dist[u]:
            continue
        if u==t:
            route = []
            while u!=s:
                u,key = pred[u]
                route.append(key)
            return d,route
        for v,c,key in adj.get(u,()):
            z = d+((scale+c-1)//c if scale else 1)
            if v not in dist or z<dist[v]:
                dist[v] = z
                pred[v] = u,key
                heappush(queue,(z,v))
    return None


def optimize(factors,s,t,scale,stats):
    balances = [[0]*len(f.ports) for f in factors]
    M = sum(len(f.ports)*(len(f.ports)-1) for f in factors)
    value = rounds = hops = repeated = 0
    while True:
        adj = defaultdict(list)
        for h,(f,b) in enumerate(zip(factors,balances)):
            for u,v,c,i,j in exchanges(f,b):
                adj[u].append((v,c,(h,i,j)))
        result = path(adj,s,t,scale)
        if result is None:
            stats.update(pairs=M,rounds=rounds,hops=hops,repeated=repeated)
            return value,balances
        length,route = result
        if length>scale:
            _,route = path(adj,s,t,0)
            hops += 1
        direction = {}
        for h,i,j in route:
            if h not in direction:
                direction[h] = [0]*len(factors[h].ports)
            direction[h][i] += 1
            direction[h][j] -= 1
        repeated += int(len(direction)<len(route))
        step = min((cap-used)//z for h,d in direction.items()
                   for cap,used,z in zip(factors[h].table,sums(balances[h]),sums(d))
                   if z>0)
        assert step>=max(1,scale//length)
        for h,d in direction.items():
            balances[h] = [a+step*z for a,z in zip(balances[h],d)]
        value += step
        rounds += 1
        assert rounds<=4*M*(scale.bit_length()+1)


def solve(n,edges,s=0,t=None,*,width=4,extra=(),order=None,stats=None):
    """Any directed integer graph. Time depends on the measured remaining kernel."""
    if t is None:
        t = n-1
    if stats is None:
        stats = {}
    assert 0<=s<n and 0<=t<n and s!=t and width>=0
    assert all(0<=u<n and 0<=v<n and c>=0 and isinstance(c,int) for u,v,c in edges)
    pieces = compress(n,edges,s,t,width,set(extra),order,stats)
    scale = 1<<sum(c for u,v,c in edges).bit_length()
    value,balances = optimize(pieces,s,t,scale,stats)
    x = recover(pieces,balances,len(edges))
    answer = verify_transport(n,edges,s,t,[a for z in x for a in (z,0)]+[value])
    assert answer is not None and answer[0]==value
    return answer
