"""Path deletion with fresh edges, and a separate multiscale certificate."""
from collections import defaultdict,deque
from math import isqrt


def path(edges,adj,start,end):
    parent = {start:None}
    todo = deque([start])
    while todo and end not in parent:
        v = todo.popleft()
        for e in adj[v]:
            x,y = edges[e]
            w = x+y-v
            if w not in parent:
                parent[w] = (e,1 if x==v else -1,v)
                todo.append(w)
    if end not in parent:
        return None
    out = []
    while end!=start:
        e,s,end = parent[end]
        out.append((e,s))
    return out[::-1]


def run(n,edges,reserve):
    # Reference policy: keep up to reserve extra edges. For tests only.
    adj = [dict() for _ in range(n)]
    live = set()
    snapshots = []
    cycles = []
    for e,(x,y) in enumerate(edges):
        snapshots.append(frozenset(live))
        back = path(edges,adj,y,x)
        if back is None or len(live)<reserve:
            live.add(e)
            adj[x][e] = adj[y][e] = None
        else:
            cycles.append([(e,1)]+back)
            for j,_ in back:
                live.remove(j)
                u,v = edges[j]
                del adj[u][j]
                adj[v].pop(j,None)
    return cycles,snapshots


def split(n,edges,ids,A,reserve):
    """Delete surplus edges and forest separators. Return the forbidden IDs."""
    forest = [[] for _ in range(n)]
    representative = list(range(n))
    def find(v):
        while representative[v]!=v:
            representative[v] = representative[representative[v]]
            v = representative[v]
        return v
    removed = set()
    for e in sorted(ids):
        u,v = edges[e]
        a,b = find(u),find(v)
        if a==b:
            removed.add(e)
        else:
            representative[a] = b
            forest[u].append((v,e))
            forest[v].append((u,e))
    assert len(removed)<=reserve
    parent = {}
    order = []
    for v in range(n):
        if v in parent:
            continue
        todo = [v]
        parent[v] = None
        while todo:
            x = todo.pop()
            order.append(x)
            for y,_ in forest[x]:
                if y!=parent[x]:
                    parent[y] = x
                    todo.append(y)
    mass = {}
    cut = set()
    for v in reversed(order):
        mass[v] = 1+sum(mass[y] for y,e in forest[v] if y!=parent[v])
        if mass[v]>=A:
            cut.add(v)
            mass[v] = 0
            removed.update(e for y,e in forest[v])
    assert len(cut)*A<=n
    comp = [None]*n
    for v in order:
        p = parent[v]
        comp[v] = v if p is None or p in cut or v in cut else comp[p]
    count = defaultdict(int)
    for v in comp:
        count[v] += 1
    assert max(count.values())<=A
    return removed,comp


def depth(q,one_hidden):
    if not one_hidden:
        return q.bit_length()
    a,b,h = 1,1,0
    while a<=q:
        a,b,h = b,a+b,h+1
    return h


def witness(cycle,one_hidden,base,F):
    # The interval (i,j) uses the exit of edge i and the entry of edge j.
    # Unrolled indices ensure that a one-edge cycle starts with two ports.
    k = len(cycle)
    root = max(range(k),key=lambda i:cycle[i][0])
    todo = [(root,root+k)]
    D = base
    for level in range(depth(k,one_hidden)):
        T = F*D//2
        nxt = []
        for i,j in todo:
            x,s = cycle[i%k]
            y,t = cycle[j%k]
            if one_hidden and s<0 and t>0:
                continue
            assert abs(x-y)<=D
            start = min(x,y)//T*T
            assert start<=min(x,y)<=max(x,y)<start+2*T
            mid = max(range(i+1,j),key=lambda v:cycle[v%k][0],default=None)
            if mid is None or cycle[mid%k][0]<start:
                old = [cycle[v%k][0] for v in range(i+1,j)]
                return level,start,(x,int(s>0)),(y,int(t<0)),old
            nxt.extend(((i,mid),(mid,j)))
        D *= F
        todo = nxt
    raise AssertionError('timestamp descent ran out of levels')


def certificate(n,edges,cycles,snapshots,reserve,one_hidden,F=4):
    assert F>=4 and F%2==0
    freq = defaultdict(int)
    seen = set()
    groups = {}
    for cycle in cycles:
        level,b,x,y,old = witness(cycle,one_hidden,max(1,reserve),F)
        assert x!=y and (not one_hidden or x[1] or y[1])
        assert set(old)<=snapshots[b]
        W = max(1,reserve)*F**level
        A = max(1,n//(W*isqrt(F)))
        if (level,b) not in groups:
            groups[level,b] = split(n,edges,snapshots[b],A,reserve)
        bad,index = groups[level,b]
        hit = bad.intersection(old)
        if hit:
            charge = ('separator',level,b,min(hit))
        else:
            assert index[edges[x[0]][x[1]]]==index[edges[y[0]][y[1]]]
            charge = ('pair',level,b,x,y)
        assert charge not in seen
        seen.add(charge)
        freq[charge[0]] += 1
    return freq['separator'],freq['pair']
