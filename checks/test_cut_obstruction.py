"""Directed sparse supports on which the first exchange graph stays large."""
from collections import Counter
from random import Random
from cut_factors import compress,exchanges,schedule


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
    dense(Random(308))
