"""M64. Coordinate ascent on fixed cut rows with deferred box evaluations.

All vectors except widths are integer numerators on one fixed grid.
No LAPACK, exact-flow, or approximate-flow routine is used here.
"""
from dataclasses import dataclass
from heapq import heapify, heappop, heappush


class Hierarchy:
    """Leaves 0..n-1, parents have larger IDs, last node is the root."""

    def __init__(self, n, arcs, parent):
        self.n = n
        self.parent = list(parent)
        root = len(parent)-1
        assert root >= n and parent[root] == -1
        depth = [0]*len(parent)
        for i in reversed(range(root)):
            assert i < parent[i] <= root and parent[i]>=n
            depth[i] = depth[parent[i]]+1
        self.inc = []
        for a,b,_ in arcs:
            path = []
            while a != b:
                if depth[a] >= depth[b]:
                    path.append((a,1))
                    a = parent[a]
                else:
                    path.append((b,-1))
                    b = parent[b]
            self.inc.append(path)
        self.width = max(1,max(map(len,self.inc),default=0))

    def targets(self,b):
        assert len(b)==self.n and sum(b)==0
        sums = list(b)+[0]*(len(self.parent)-self.n)
        for v,p in enumerate(self.parent[:-1]):
            sums[p] += sums[v]
        return sums[:-1]


def leaves(n,arcs,weights):
    """Singleton rows only. Quality is input dependent."""
    return Hierarchy(n,arcs,[n]*n+[-1])


@dataclass
class Stats:
    moves: int = 0
    reads: int = 0
    notifications: int = 0
    score: int = 0
    limit: int = 0
    rows: int = 0


def sweep(family, widths, base, lower, upper, demand, grid, J, budget,
          *, stats=None, eager=False, audit=False, reciprocal=None, potential_out=None):
    """Return an approximate solution or None when the energy limit is exceeded.

    Every row error in the returned vector is <= row width/J.
    A witness of squared distance <= budget guarantees no abort.
    """
    smooth = 1 if reciprocal is None else 4
    if reciprocal is not None:
        assert all(x==w*grid and lo*2==x and x<=hi<=2*x
                   for w,x,lo,hi in zip(widths,base,lower,upper))
    assert J>=1 and grid >= 8*smooth*J*sum(widths) and budget>=0
    assert all(w>=1 and type(w) is int for w in widths)
    assert len(base)==len(lower)==len(upper)==len(widths)==len(family.inc)
    assert all(a<=x<=b for a,x,b in zip(lower,base,upper))
    if stats is None:
        stats = Stats()
    stats.limit = int(budget*grid*grid)
    errors = family.targets(demand)
    rows = stats.rows = len(errors)
    width, slope = [0]*rows, [0]*rows
    potential, clock = [0]*rows, [0]*rows
    delay = []
    heaps = [[] for _ in range(rows)]
    stored = list(base)
    for i,(w,x,path) in enumerate(zip(widths,base,family.inc)):
        unit = (8 if reciprocal is None else 64)*J*max(1,len(path))*w
        delay.append((grid+unit-1)//unit)
        for j,sign in path:
            width[j] += w
            slope[j] += w*w
            errors[j] -= sign*x
            heaps[j].append((delay[i],i))
    for heap in heaps:
        heapify(heap)
    dirty = []
    queued = [False]*rows

    def enqueue(j):
        if not queued[j] and 2*J*abs(errors[j]) > grid*width[j]:
            queued[j] = True
            dirty.append(j)

    def read(i):
        stats.reads += 1
        delta = sum(sign*potential[j] for j,sign in family.inc[i])
        if reciprocal is not None:
            d = grid-widths[i]*delta
            return (upper[i] if d<=0 else
                    max(lower[i],min(upper[i],widths[i]*grid*grid//d)))
        return max(lower[i],min(upper[i],base[i]+widths[i]**2*delta))

    def refresh(i):
        x = read(i)
        change = x-stored[i]
        if change:
            stored[i] = x
            for j,sign in family.inc[i]:
                errors[j] -= sign*change
                enqueue(j)

    for j in range(rows):
        enqueue(j)
    while dirty:
        j = dirty.pop()
        queued[j] = False
        r = errors[j]
        if 2*J*abs(r) <= grid*width[j]:
            continue
        if not width[j]:
            # A zero-width cut has nonzero demand.
            return None
        step = abs(r)//(2*smooth*slope[j])
        assert step>0
        stats.moves += 1
        stats.score += step*abs(r)
        if stats.score > stats.limit:
            return None
        potential[j] += step if r>0 else -step
        clock[j] += step
        if eager:
            for _,i in heaps[j]:
                refresh(i)
        else:
            # Only this row's timer changes. An edge read from another
            # row does not postpone its scheduled notification here.
            heap = heaps[j]
            while heap and heap[0][0] <= clock[j]:
                _,i = heappop(heap)
                stats.notifications += 1
                refresh(i)
                heappush(heap,(clock[j]+delay[i],i))
        enqueue(j)
        if audit:
            for i,w in enumerate(widths):
                assert abs(stored[i]-read(i))*8*J <= grid*w
    if potential_out is not None:
        potential_out.extend(sum(sign*potential[j] for j,sign in path)
                             for path in family.inc)
    if reciprocal is not None:
        reciprocal.extend(sum(sign*potential[j] for j,sign in path)
                          for path in family.inc)
    out = [read(i) for i in range(len(base))]
    for i,path in enumerate(family.inc):
        for j,sign in path:
            errors[j] -= (out[i]-stored[i])*sign
    assert all(J*abs(r)<=grid*w for r,w in zip(errors,width))
    return out


def spanning(n,arcs,weights):
    """Tree cuts of a maximum spanning forest, plus singleton rows.

    Every non-loop edge is incident to dist_T(a,b)+2 rows. This can
    be large even if many other edges have small tree distance.
    """
    uf, size = list(range(n)), [1]*n

    def root(a):
        while uf[a] != a:
            uf[a] = uf[uf[a]]
            a = uf[a]
        return a

    adj = [[] for _ in range(n)]
    for i in sorted(range(len(arcs)),key=weights.__getitem__,reverse=True):
        u,v,_ = arcs[i]
        a,b = root(u),root(v)
        if a==b:
            continue
        if size[b]>size[a]:
            a,b = b,a
        uf[b] = a
        size[a] += size[b]
        adj[u].append((v,i))
        adj[v].append((u,i))
    order = []
    prev, edge = [-1]*n, [-1]*n
    for v in range(n):
        if prev[v] != -1:
            continue
        prev[v] = v
        stack = [v]
        while stack:
            a = stack.pop()
            order.append(a)
            for b,i in adj[a]:
                if b!=prev[a]:
                    prev[b] = a
                    edge[b] = i
                    stack.append(b)
    parent = [-1]*(2*n+1)
    for j,v in enumerate(reversed(order)):
        parent[v] = n+j
    for v,p in enumerate(prev):
        parent[parent[v]] = parent[p] if p!=v else 2*n
    family = Hierarchy(n,arcs,parent)
    cuts = [0]*(2*n)
    for w,path in zip(weights,family.inc):
        for j,_ in path:
            cuts[j] += w
    family.quality = max([1]+[(cuts[parent[v]]+weights[e]-1)//weights[e]
                              for v,e in enumerate(edge) if e>=0])
    return family
