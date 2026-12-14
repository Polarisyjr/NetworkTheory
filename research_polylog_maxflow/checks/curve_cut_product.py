"""Check nested cut records on an actual subgraph of the unit cubic lattice."""
from collections import Counter
from fractions import Fraction
from itertools import product
from heapq import heappop, heappush
from curve_broken_cycles import cycles, runs, flow
from curve_cycle_chain import check, ends, adjacency, length, gain, add, rev


def core(L):
    g = {1:(2,0,L),2:(2,0,L),3:(0,1,L),4:(0,1,L),
         5:(1,3,L),6:(1,3,L),7:(2,3,1)}
    table = [[1,3,5,-7],[2,4,6,-7],[1,-2],[5,-6]]
    assert max(Counter(abs(i) for w in table for i in w).values()) == 2
    for w in table:
        check(g,w,ends(g,w[0])[0],ends(g,w[0])[0])
    ratios = []
    for w in cycles(g):
        f = flow(w)
        a,b = f[3],f[4]
        coeff = [a,b,f[1]-a,f[5]-a]
        out = Counter()
        for x,c in zip(coeff,table):
            add(out,c,x)
        assert all(out[j] == f[j] for j in g)
        ratios.append(Fraction(sum(abs(x)*length(g,c) for x,c in zip(coeff,table)),
                               length(g,w)))
    assert len(ratios) == 11 and max(ratios) <= 6
    y = {3:1,4:-1}
    alive = {i:e for i,e in g.items() if i != 7}
    assert max(Fraction(abs(gain(y,w)),length(g,w)) for w in cycles(alive)) == Fraction(1,L)
    assert all(gain(y,w)==0 for w in table if -7 not in w)
    pieces = [runs(w,{7})[0] for w in table if -7 in w]
    assert [(length(g,w),gain(y,w)) for w in pieces] == [(3*L,1),(3*L,-1)]
    return pieces


def dist(g,adj,u):
    d = {}
    q = [(0,u)]
    while q:
        v,x = heappop(q)
        if x in d:
            continue
        d[x] = v
        for j in adj[x]:
            heappush(q,(v+g[abs(j)][2],ends(g,j)[1]))
    return d


def cover(L,paths):
    g = {}
    choices = []
    for i,path in sorted(paths.items()):
        ids = []
        for x,y in zip(path,path[1:]):
            ids.append(len(g)+1)
            g[ids[-1]] = x,y,(L if len(path)==2 and i!=7 else 1)
        if i in (2,3,4,6):
            choices.append(sorted({ids[0],ids[len(ids)//2],ids[-1]}))
    adj = adjacency(g,g)
    trees = []
    for removed in product(*choices):
        keep = set(g)-set(removed)
        t = adjacency(g,keep)
        assert len(keep)==len(adj)-1 and len(g) in keep
        assert len(dist(g,t,min(adj)))==len(adj)
        trees.append(t)
    stretch = Fraction(1)
    for u in adj:
        d = dist(g,adj,u)
        ds = [dist(g,t,u) for t in trees]
        stretch = max(stretch,max(Fraction(min(a[v] for a in ds),d[v]) for v in adj if u!=v))
    assert stretch<=21
    print('L',L,'trees',len(trees),'max pair stretch',stretch)


def arm(d,L,i,y,side):
    b = d+L-2
    if side:
        t = 3*y-1
        inner = [(d+1,y,0)]+[(x,t,0) for x in range(d+1,b)]+[(b-1,y,0)]
    else:
        inner = [(x,y,(-1)**i) for x in range(d,b+1)]
    path = [(d,y,0)]+inner+[(b,y,0)]
    return path if y else path[::-1]


def main():
    g,grad,used,interior = {},{},set(),set()
    def put(path,sgn=0):
        assert not set(path[1:-1]) & used and not {path[0],path[-1]} & interior
        assert len(set(path))==len(path)
        used.update(path)
        interior.update(path[1:-1])
        w = []
        for u,v in zip(path,path[1:]):
            assert sum(abs(a-b) for a,b in zip(u,v))==1
            w.append(len(g)+1)
            g[w[-1]] = u,v,1
            grad[w[-1]] = Fraction(sgn,5)
        return w
    c = [[(0,0,0),(-1,0,0),(-2,0,0),(-2,1,0),(-1,1,0),(0,1,0)],
         [(0,0,0),(0,0,-1),(0,0,-2),(0,1,-2),(0,1,-1),(0,1,0)]]
    root = [put(c[0],1),put(c[1],-1)]
    center = root
    d = 0
    for i in range(8):
        L = 5*3**i
        b = d+L-2
        paths = {1+4*y+s:arm(d,L,i,y,s) for y in range(2) for s in range(2)}
        paths[7] = [(b,0,0),(b,1,0)]
        lift = {j:put(w) for j,w in paths.items()}
        for k in range(2):
            lift[3+k] = center[k]
            paths[3+k] = c[k] if not i else [(d,0,0),(d,1,0)]
        if i<3:
            cover(L,paths)
        pieces = core(L)
        center = [sum((lift[j] for j in piece),[]) for piece in pieces]
        w = center[0]+rev(center[1])
        check(g,w,(b,0,0),(b,0,0))
        assert len(set(map(abs,w)))==len(w)==6*L and gain(grad,w)==2
        assert Fraction(gain(grad,root[0]+rev(root[1])),10)==Fraction(1,5)
        assert len({frozenset((u,v)) for u,v,_ in g.values()})==len(g)
        print('cuts',i+1,'lifted length',len(w),'loss',3**(i+1))
        d = b
    print('11 cycles per core, unit lattice embedding, distinct lifted edges passed')


if __name__ == '__main__':
    main()
