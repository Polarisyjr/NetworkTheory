"""Blind prefix pairing on independent endpoint labels. Exposes every edge ID."""
from collections import defaultdict
from curve_forest_pack import build


def plan(n,d):
    # q = next power of two above ceil(log2 n). Finite tiny inputs may
    # have no room for the asymptotic parameter choice.
    h = max(1,((n-1).bit_length()-1).bit_length())
    q = 1<<h
    a = max(2,d//16)
    lo,hi = 0,n+1
    while hi-lo>1:
        x = (lo+hi)//2
        if 2*x**(h+2)*d**h<=n*(64*q)**(h-1):
            lo = x
        else:
            hi = x
    b = max(1,(lo-1)//a)
    B = 1+a*b
    r = max(1,d*B//(64*q))
    L = n//(2*B*r**(h-1))
    return a,b,[r]*(h-1),L


def reverse(path):
    return [(e,-s) for e,s in path[::-1]]


def stage(rows,width,r):
    """Only the first label and the bucket of the second enter the key."""
    assert width%r==0
    nxt = width//r
    bins = {}
    result = []
    for start,stop,p in rows:
        assert start//width==stop//width
        key = (start,stop//nxt)
        if key in bins:
            y,v = bins.pop(key)
            result.append((y,stop,reverse(v)+p))
        else:
            bins[key] = stop,p
    return result


def closed(rows):
    bins = defaultdict(list)
    for x,y,p in rows:
        bins[x,y].append(p)
    return [p[0]+reverse(p[1]) for p in bins.values() if len(p)==2]


def select(candidates,labels,rng):
    # Greedy includes all local minima by hub incidence in this order.
    ranked = list(candidates)
    rng.shuffle(ranked)
    seen = set()
    result = []
    for p in ranked:
        touch = {v for i,s in p for v in labels[i]}
        if seen.isdisjoint(touch):
            result.append(p)
            seen.update(touch)
    return result


def expand(pairs,parent,path):
    """XOR of root routes. Split every even component, including two-cycles."""
    support = set()
    for i,s in path:
        assert i not in support
        support.add(i)
        for v in pairs[i]:
            while parent[v] is not None:
                v,e = parent[v]
                support.symmetric_difference_update((e,))
    adj = defaultdict(list)
    for i in sorted(support):
        u,v = pairs[i]
        adj[u].append((i,1,v))
        adj[v].append((i,-1,u))
    assert all(len(row)%2==0 for row in adj.values())
    circuits = []
    for start in adj:
        v = start
        stack = []
        seen = {v:0}
        while adj[v]:
            i,s,w = adj[v].pop()
            if i not in support:
                continue
            support.remove(i)
            stack.append((i,s,w))
            if w in seen:
                k = seen[w]
                circuits.append([(e,z) for e,z,_ in stack[k:]])
                while len(stack)>k:
                    _,_,x = stack.pop()
                    if x!=w:
                        del seen[x]
            else:
                seen[w] = len(stack)
            v = w
        assert v==start and not stack
    assert not support
    return circuits


def pack(n,pairs,d,rng,shape=None):
    a,b,radices,L = shape if shape is not None else plan(n,d)
    width = L
    for r in radices:
        width *= r
    assert width*(1+a*b)<=n//2
    if not width:
        return [],{'failed':'size'}
    half = len(pairs)//2
    forest = build(n,pairs,half,a,b,width)
    if not forest:
        return [],{'failed':'forest'}
    parent,arm,hubs = forest
    labels = {i:(hubs[u],hubs[v]) for i in range(half,len(pairs))
              for u,v in [pairs[i]] if u in hubs and v in hubs}
    rows = [(x,y,[(e,1)]) for e,(x,y) in labels.items()]
    counts = [len(rows)]
    for r in radices:
        rows = stage(rows,width,r)
        width //= r
        counts.append(len(rows))
    candidates = closed(rows)
    kept = select(candidates,labels,rng)
    cycles = [c for p in kept for c in expand(pairs,parent,p)]
    return cycles,dict(counts=counts,candidates=len(candidates),kept=len(kept))
