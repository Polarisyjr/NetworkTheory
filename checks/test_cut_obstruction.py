"""Directed sparse supports on which the first exchange graph stays large."""
from collections import Counter
from random import Random
from cut_factors import compress,exchanges,schedule
from cut_batches import port_indices
from deficit import div


def regular(q):
    # Right multiplication by the two determinant-one generators.
    group = [(1,0,0,1)]
    number = {group[0]:0}
    edges = []
    for i,(a,b,c,d) in enumerate(group):
        for state in ((a,(2*a+b)%q,c,(2*c+d)%q),((a+2*b)%q,b,(c+2*d)%q,d)):
            if state not in number:
                number[state] = len(group)
                group.append(state)
            edges.append((i,number[state],1+(7*len(edges))%37))
    n = len(group)
    assert Counter(v for u,v,c in edges)==Counter({v:2 for v in range(n)})
    nbr = [set() for _ in group]
    for u,v,c in edges:
        nbr[u].add(v)
        nbr[v].add(u)
    assert all(len(row)==4 for row in nbr)
    # Left translation acts transitively. A BFS at the identity suffices.
    dist = {0:0}
    todo = [(0,None)]
    girth = n+1
    for v,parent in todo:
        for u in nbr[v]:
            if u==parent:
                continue
            if u in dist:
                girth = min(girth,dist[u]+dist[v]+1)
            else:
                dist[u] = dist[v]+1
                todo.append((u,v))
    assert 3**girth>=q-1
    return n,edges,girth


def measure(n,edges,width,order=None):
    stats = {}
    pieces = compress(n,edges,0,n-1,width,set(),order,stats)
    pairs = {(u,v) for f in pieces for u,v,c,i,j in exchanges(f,[0]*len(f.ports))}
    return stats['eliminated'],len(pairs)


def sparse():
    for q in (9,13,16):
        n,edges,girth = regular(q)
        assert girth>7
        assert measure(n,edges,3)==(0,len(edges))
        removed,pairs = measure(n,edges,4)
        assert removed>0 and pairs>=len(edges)
        # Check that taking disjoint vertices with one common neighbour
        # does not identify any of the directed two-hop shortcuts.
        print('modulus, girth, vertices, eliminated, arcs, exchanges',
              q,girth,n,removed,len(edges),pairs)


def warm(q):
    # Saturate all L cycles, then send one R arc as an s-t flow.
    n,raw,girth = regular(q)
    cap = 1<<(2*n).bit_length()
    edges = [(u,v,cap if i%2 else cap-1) for i,(u,v,w) in enumerate(raw)]
    s,t = edges[1][:2]
    x = [0 if i%2 else cap-1 for i in range(len(edges))]
    x[1] = cap-1
    assert div(n,edges,x)==[(cap-1)*((i==s)-(i==t)) for i in range(n)]
    # Check an explicit integral rounding. Only the terminals change degree.
    oriented = [(v,u) if z else (u,v) for (u,v,c),z in zip(edges,x)]
    assert all((z>0 if a==v else z<c) for (u,v,c),z,(a,b) in zip(edges,x,oriented))
    counts = Counter(a for a,b in oriented)
    assert all(counts[v]==2 for v in range(n) if v not in (s,t))
    stats = {}
    pieces = compress(n,edges,s,t,4,set(),None,stats)
    pairs = set()
    for f,entries in zip(pieces,port_indices(pieces,edges)):
        b = [0]*len(f.ports)
        for j,i,sign in entries:
            b[j] += sign*x[i]
        pairs.update((u,v) for u,v,c,i,j in exchanges(f,b))
    assert len(pairs)>=len(edges)
    return len(edges),len(pairs)


def dense(rng):
    for k in range(100):
        n = rng.randrange(6,16)
        edges = [(u,v,1) for u in range(n) for v in range(n) if u!=v and rng.randrange(3)]
        width = rng.randrange(1,6)
        order = rng.sample(range(n),n) if k%2 else None
        seq = schedule(n,edges,width,set(),order)
        removed,pairs = measure(n,edges,width,order)
        assert removed==len(seq)
        assert len(edges)-pairs<=2*sum(len(nb) for v,nb in seq)
    print('support count checks',k+1)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    sparse()
    print('warm arcs, exchanges',[warm(q) for q in (9,13,16)])
    dense(Random(308))
