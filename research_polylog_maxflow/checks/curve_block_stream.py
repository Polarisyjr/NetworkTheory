"""Enumerate one shared value at a time on blocks of arbitrary length."""
from collections import defaultdict


class TooWide(Exception):
    pass


def plan(a,h=None):
    """Each input layer has 2N directed edges. Return block length and cuts."""
    assert a>=8
    b = a.bit_length()-1
    if h is None:
        h = max(3,b+b.bit_length()-1-6)
    assert h>=3
    lo,hi = 0,a
    while hi-lo>1:
        w = (lo+hi)//2
        if (h+1)*w+((w<<h)-1).bit_length()>=a:
            hi = w
        else:
            lo = w
    w = hi
    k = w<<h
    e = (h+1)*w+(k-1).bit_length()-a
    assert 0<=e<=h+1
    cuts = [w*i for i in range(h)]
    cuts[-1] += e
    assert cuts[-1]<=a
    return w,cuts


def capped(rows,limit,stats):
    out = []
    for row in rows:
        if len(out)>=limit:
            raise TooWide
        out.append(row)
    stats['peak'] = max(stats['peak'],len(out))
    stats['rows'] += len(out)
    return out


def extend(rows,adj,reverse):
    for x,y,tree in rows:
        for v,e in adj.get(x if reverse else y,()):
            if reverse:
                yield v,y,(e,tree)
            else:
                yield x,v,(tree,e)


def block(a,group,bits,stack,reverse,limit,stats):
    # Start at the outer end, proceeding in the order of the search.
    rows = ((v,v,None) for v in range(group,1<<a,1<<bits))
    for adj in stack:
        rows = capped(extend(rows,adj,reverse),limit,stats)
    return rows


def join(left,right,bits):
    # Two child references instead of copying long edge sequences.
    mask = (1<<bits)-1
    by_key = defaultdict(list)
    for m,y,path in right:
        by_key[m,y&mask].append((y,path))
    for x,m,path in left:
        for y,tail in by_key.get((m,x&mask),()):
            yield x,y,(path,tail)


def flatten(tree):
    stack = [tree]
    while stack:
        v = stack.pop()
        if isinstance(v,tuple):
            stack.extend((v[1],v[0]))
        elif v is not None:
            yield v


def stream(a,pairs,blocks,cuts,stats,cap=2):
    """blocks contains the layer IDs in edge order, grouped into blocks."""
    n = 1<<a
    limit = cap*n
    assert len(blocks)==1<<len(cuts) and cuts==sorted(cuts) and cuts[-1]<=a
    stats.update(peak=0,rows=0,groups=1<<cuts[1],completed=0,found=0)
    stacks = []
    for j,chunk in enumerate(blocks):
        stack = []
        for layer in (chunk[::-1] if j%2 else chunk):
            adj = defaultdict(list)
            for e in layer:
                x,y = pairs[e]
                if j%2:
                    x,y = y,x
                adj[x].append((y,e))
            stack.append(adj)
        stacks.append(stack)
    for group in range(1<<cuts[1]):
        tables = [block(a,group,cuts[1],stack,j%2,limit,stats)
                  for j,stack in enumerate(stacks)]
        for c in cuts[1:]:
            tables = [capped(join(left,right,c),limit,stats)
                      for left,right in zip(tables[::2],tables[1::2])]
        for x,y,tree in join(*tables,a):
            assert x==y
            if stats['found']>=limit:
                raise TooWide
            stats['found'] += 1
            yield tuple(flatten(tree))
        stats['completed'] += 1


def directed(pairs,trail):
    """Split a closed trail into directed vertex-simple cycles."""
    start = pairs[trail[0]][0]
    vertices = [start]
    where = {start:0}
    path = []
    for e in trail:
        x,y = pairs[e]
        assert vertices[-1]==x
        path.append(e)
        if y in where:
            j = where[y]
            yield [(v,1) for v in path[j:]]
            del path[j:]
            while vertices[-1]!=y:
                del where[vertices.pop()]
        else:
            where[y] = len(vertices)
            vertices.append(y)
    assert not path and vertices==[start]


def pack(n,pairs,h=None,cap=2,observe=None):
    a = n.bit_length()-1
    if a<8:
        return [[(e,1)] for e,(x,y) in enumerate(pairs) if x==y],{'small':True}
    w,cuts = plan(a,h)
    N = 1<<a
    k = w<<len(cuts)
    stats = dict(w=w,k=k,cuts=cuts)
    ids = []
    for e,(x,y) in enumerate(pairs):
        if x<N and y<N:
            ids.append(e)
            if len(ids)==2*N*k:
                break
    if len(ids)<2*N*k:
        stats['insufficient'] = True
        return [],stats
    layers = [ids[i:i+2*N] for i in range(0,len(ids),2*N)]
    blocks = [layers[i:i+w] for i in range(0,k,w)]
    used = set()
    cycles = []
    try:
        for path in stream(a,pairs,blocks,cuts,stats,cap):
            if observe is not None:
                observe(path)
            if used.isdisjoint(path):
                used.update(path)
                cycles.extend(directed(pairs,path))
    except TooWide:
        stats['overflow'] = True
        return [],stats
    stats.update(selected=len(used)//k,covered=len(used))
    return cycles,stats
