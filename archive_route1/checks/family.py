"""Adapter for nested partitions. No construction from a paper is assumed."""
from fractions import Fraction
from cut_sweep import Hierarchy


def from_partitions(n,arcs,levels):
    """Pass partitions finest first, omitting the singletons and common root."""
    assert n>0
    child = list(range(n))
    parent = [None]*n
    for ids in levels:
        assert len(ids)==n
        index = {}
        for v,key in enumerate(ids):
            if key not in index:
                index[key] = len(parent)
                parent.append(None)
            node = child[v]
            if parent[node] is not None and parent[node]!=index[key]:
                raise ValueError('Partitions do not coarsen')
            parent[node] = index[key]
            child[v] = index[key]
    for node in child:
        parent[node] = len(parent)
    return Hierarchy(n,arcs,parent+[-1])


def exact_quality(n,arcs,weights,C):
    """Exponential diagnostic. None indicates unbounded quality."""
    assert n==C.n and len(weights)==len(arcs)==len(C.inc)
    caps = [0]*len(C.parent)
    for w,path in zip(weights,C.inc):
        for j,_ in path:
            caps[j] += w
    q = Fraction(1)
    inf = sum(caps)+1
    for side in range(1,1<<(n-1)):
        mask = [(side>>v)&1 for v in range(n)]
        width = sum(w for (a,b,_),w in zip(arcs,weights) if mask[a]!=mask[b])
        cost = [[0,0] for _ in C.parent]
        for v,x in enumerate(mask):
            cost[v][1-x] = inf
        for v,p in enumerate(C.parent[:-1]):
            a,b = cost[v]
            cost[p][0] += min(a,b+caps[v])
            cost[p][1] += min(b,a+caps[v])
        val = min(cost[-1])
        if width:
            q = max(q,Fraction(val,width))
        elif val:
            return None
    return q
