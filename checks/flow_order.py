"""Exact ordered cut sweep. Vertices with equal level are processed together."""
from fractions import Fraction as Q
from heapq import heappush, heappop

from deficit import div, mass, residual, round_deficit


def sweep(n, edges, b, x, level, conductance=None, grid=None):
    """Return a violating set, or the new box point and an ordered dual."""
    m = len(edges)
    if conductance is None:
        conductance = [1]*m
    assert len(x)==m==len(conductance) and len(b)==n==len(level)
    assert sum(b)==0 and all(a>0 for a in conductance)
    assert all(0<=t<=u for t,(_,_,u) in zip(x,edges))
    rank = {v:j for j,v in enumerate(sorted(set(level)))}
    r = [rank[v] for v in level]
    h = len(rank)
    starts,ends = [[] for _ in range(h)],[[] for _ in range(h)]
    demand = [0]*h
    for j,t in zip(r,residual(n,edges,x,b)):
        demand[j] += t
    caps,sign = [],[]
    for i,((a,v,u),t) in enumerate(zip(edges,x)):
        l,k = r[a],r[v]
        s = 1 if l<k else -1
        cap = u-t if s==1 else t
        caps.append(cap)
        sign.append(s)
        if l!=k and cap:
            starts[min(l,k)].append(i)
            ends[max(l,k)].append(i)
    # Active sum equals intercept + slope*clock. State 2 means full.
    state = [0]*m
    begin = [0]*m
    heap = []
    answer = list(x)
    prices = []
    need = room = 0
    clock = intercept = slope = Q(0)
    for j in range(h):
        for i in ends[j]:
            room -= caps[i]
            if state[i]==2:
                z = caps[i]
                intercept -= z
            else:
                g = conductance[i]
                z = g*(clock-begin[i])
                slope -= g
                intercept += g*begin[i]
            answer[i] += sign[i]*z
            state[i] = 0
        for i in starts[j]:
            room += caps[i]
            state[i] = 1
            begin[i] = clock
            g = conductance[i]
            heappush(heap,(clock+Q(caps[i],g),i))
            slope += g
            intercept -= g*clock
        need += demand[j]
        if need>room:
            cut = {a for a in range(n) if r[a]<=j}
            assert sum(b[t] for t in cut)>sum(u for a,v,u in edges if a in cut and v not in cut)
            return cut,None,None
        old = clock
        while True:
            while heap and not state[heap[0][1]]:
                heappop(heap)
            if intercept+slope*clock < need:
                assert slope>0
                clock = Q(need-intercept,slope)
                if grid:
                    clock = Q(-(-clock*grid//1),grid)
            if not heap or clock<heap[0][0]:
                break
            stop,i = heappop(heap)
            assert state[i]==1
            slope -= conductance[i]
            intercept += caps[i]+conductance[i]*begin[i]
            state[i] = 2
        prices.append(clock-old)
    assert not slope and not intercept and not room and not need
    y = [Q(0)]*h
    for j in reversed(range(h-1)):
        y[j] = y[j+1]+prices[j]
    return None,answer,[y[j] for j in r]


def recover(n,edges,x,b):
    den = 1<<(32*len(edges)).bit_length()
    y = [round(t*den) for t in x]
    if mass(residual(n,edges,y,[d*den for d in b]))>=den:
        return None
    f = round_deficit(n,edges,y,den,b)
    assert div(n,edges,f)==b
    return f


def bfs(n,edges,b,x,reverse=False):
    """Distances from residual supply, or negated distances to residual demand."""
    adj = [[] for _ in range(n)]
    for (a,v,u),t in zip(edges,x):
        if reverse:
            a,v = v,a
        if t<u:
            adj[a].append(v)
        if t>0:
            adj[v].append(a)
    d = residual(n,edges,x,b)
    level = [n]*n
    todo = []
    for i,t in enumerate(d):
        if (t<0 if reverse else t>0):
            todo.append(i)
            level[i] = 0
    for a in todo:
        for v in adj[a]:
            if level[v]==n:
                level[v] = level[a]+1
                todo.append(v)
    return [-u for u in level] if reverse else level
