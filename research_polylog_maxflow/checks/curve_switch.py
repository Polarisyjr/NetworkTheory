"""Precompute packed paths on a public graph with one selector per switch layer."""
from collections import defaultdict
from curve_block_stream import directed
from curve_palette import layers


def public_graph(n,pairs,k,sites,rng):
    ids = layers(n,pairs,[2]*k)
    if ids is None:
        return None
    public = []
    actual = []
    for i,edges in enumerate(ids):
        bit = rng.randrange(2) if i in sites else 0
        actual.append(bit)
        dest = []
        for e in edges:
            y = pairs[e][1]
            row = [y]
            if i in sites:
                row.append(rng.randrange(n))
                row[0],row[bit] = row[bit],row[0]
            dest.append(tuple(row))
        public.append((edges,dest))
    return public,actual


def key(public,actual):
    return tuple(x for x,(_,d) in zip(actual,public) if len(d[0])==2)


def paths(public):
    n = len(public[0][0])//2
    for s in range(n):
        stack = [(s,(),())]
        while stack:
            v,seq,p = stack.pop()
            if len(p)==len(public):
                yield s,v,seq,p
                continue
            edges,dest = public[len(p)]
            for j in (2*v,2*v+1):
                for b,y in enumerate(dest[j]):
                    digits = (b,) if len(dest[j])==2 else ()
                    stack.append((y,seq+digits,p+(edges[j],)))


def compile_tables(public):
    h = len(public)//2
    index = defaultdict(list)
    left,right = defaultdict(list),defaultdict(list)
    used = defaultdict(set)
    counts = [0,0,0,0]
    for x,z,u,p in paths(public[:h]):
        index[x,z].append((u,p))
        counts[0] += 1
    for z,x,v,q in paths(public[h:]):
        counts[1] += 1
        for u,p in index.get((x,z),()):
            counts[2] += 1
            taken = used[u,v]
            if taken.isdisjoint(p) and taken.isdisjoint(q):
                label = (u,v,len(taken)//len(public))
                left[u].append((label,p))
                right[v].append((label,q))
                taken.update(p)
                taken.update(q)
                counts[3] += 1
    return left,right,tuple(counts)


def combine(left,right):
    lookup = dict(left)
    return [lookup[t]+q for t,q in right if t in lookup]


def packed(public,actual,tables,pairs):
    h = len(public)//2
    left,right,counts = tables
    L = left.get(key(public[:h],actual[:h]),[])
    R = right.get(key(public[h:],actual[h:]),[])
    selected = combine(L,R)
    return [C for p in selected for C in directed(pairs,p)],counts+(len(L),len(R),len(selected))
