"""Two independent edge layers. A matching of duplicate hub pairs by arm."""
from collections import defaultdict


def sizes(n,d):
    # Asymptotically a ~ d/16, b ~ (n/d)^(1/3)/a. Permit tiny samples.
    x = 1
    while (2*x)**3*d<=n:
        x *= 2
    a = min(max(2,d//16),max(2,x//2))
    b = max(1,x//a)
    return a,b


def pack(n,pairs,d,shape=None):
    a,b = shape or sizes(n,d)
    B = 1+a*b
    k = n//(4*B)
    half = len(pairs)//2
    out = defaultdict(list)
    for e in range(half):
        out[pairs[e][0]].append(e)
    parent = {}
    arm = {}
    hubs = {}
    first = 0
    for h in range(2*k):
        while first in parent:
            first += 1
        root = first
        parent[root] = None
        for i in range(a):
            nodes = []
            for j in range(b):
                u = root if not j else nodes[(j-1)//2]
                while out[u]:
                    e = out[u].pop()
                    v = pairs[e][1]
                    if v not in parent:
                        break
                else:
                    return [],(a,b,k,'depleted')
                parent[v] = u,e
                arm[v] = h,i
                hubs[v] = h
                nodes.append(v)

    def climb(v):
        path = []
        while parent[v] is not None:
            v,e = parent[v]
            path.append((e,-1))
        return path

    def reverse(path):
        return [(e,-s) for e,s in path[::-1]]

    # Sorted groups keep worst-case work bounded even for a dense bucket.
    table = []
    for e in range(half,len(pairs)):
        u,v = pairs[e]
        if u in hubs and v in hubs and hubs[u]<k<=hubs[v]:
            table.append((hubs[u],hubs[v],e))
    table.sort()
    busy = set()
    cycles = []
    last = None
    for i,j,e in table:
        if last!=(i,j):
            last = i,j
            base = e
            continue
        if base is None:
            continue
        u,v = pairs[base]
        x,y = pairs[e]
        take = {arm[p] for p in (u,v,x,y)}
        if len(take)==4 and not busy.intersection(take):
            busy.update(take)
            cycles.append([(base,1)]+climb(v)+reverse(climb(y))+
                          [(e,-1)]+climb(x)+reverse(climb(u)))
        base = None
    return cycles,(a,b,k,len(table))
