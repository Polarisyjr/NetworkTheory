"""Exact front propagation with finite capacities and nonnegative arc tolls.

A segment is (tail,head,capacity,toll). Vertex 0 is the only source.
"""
from fractions import Fraction as Q
from heapq import heappush, heappop


def march(n,segments,budget,grid=None):
    """Maximal arrival times, parents in settlement order, optionally rounded up."""
    assert len(budget)==n and budget[0]==0 and min(budget)>=0
    assert grid is None or grid>=1
    adj = [[] for _ in range(n)]
    for i,(a,v,c,w) in enumerate(segments):
        assert c>0 and w>=0
        adj[a].append(i)
    T = [None]*n
    settled = []
    parents = [[] for _ in range(n)]
    weight = [0]*n
    amount = list(budget)
    # Settle (kind 0) before activating additional tied arcs (kind 1).
    heap = [(0,0,0)]
    while heap:
        t,kind,j = heappop(heap)
        if kind:
            a,v,c,w = segments[j]
            if T[v] is not None:
                continue
            weight[v] += c
            amount[v] += c*t
            parents[v].append(j)
            time = Q(amount[v],weight[v])
            assert time>=t
            if grid:
                time = Q(-(-time*grid//1),grid)
            heappush(heap,(time,0,v))
        elif T[j] is None:
            T[j] = t
            settled.append(j)
            for i in adj[j]:
                heappush(heap,(t+segments[i][3],1,i))
    return T,settled,parents


def backward(segments,state,demand,grid=None):
    """Route demand from source over the acyclic parents. No cap imposed."""
    T,settled,parents = state
    assert demand[0]==0 and min(demand)>=0
    assert all(t is not None or not d for t,d in zip(T,demand))
    z = list(demand)
    rates = [0]*len(T)
    flow = [0]*len(segments)
    for v in reversed(settled[1:]):
        total = sum(segments[i][2] for i in parents[v])
        a = Q(z[v],total)
        count = 0
        for i in parents[v]:
            u,_,c,_ = segments[i]
            count += c
            x = c*a
            if grid:
                x = Q((count*a*grid)//1-((count-c)*a*grid)//1,grid)
            flow[i] = x
            rates[v] = max(rates[v],Q(x,c))
            z[u] += x
    assert z[0]==sum(demand)
    return flow,rates


def spend(n,segments,T):
    paid = [0]*n
    for u,v,c,w in segments:
        if T[u] is not None:
            paid[v] += c*max(0,T[v]-T[u]-w)
    return paid


def pieces(n,edges,b,anchor,p):
    """Nonnegative correction segments. Shift original IDs by 2 for new terminals."""
    from deficit import residual
    from flow_order_cost import dual2
    _,y = dual2(edges,b,anchor,p)
    d = residual(n,edges,y,b)
    cols = []
    for i,(a,v,c) in enumerate(edges):
        w = abs(anchor[i]+p[a]-p[v]-y[i])
        for u,t,cap in [(a,v,c-y[i]),(v,a,y[i])]:
            l = 0
            while l<cap:
                r = min(cap,max(1,2*l))
                cols.append((u+2,t+2,r-l,w+l))
                l = r
    for i,t in enumerate(d):
        if t>0:
            cols.append((0,i+2,t,0))
        if t<0:
            cols.append((i+2,1,-t,0))
    return cols,sum(max(t,0) for t in d)


def order(n,cols,F,unit,steps=1,reverse=False):
    """Mixed prices scaled by unit. One proposed order, no spectral predictor."""
    if reverse:
        def flip(v):
            return 1-v if v<2 else v
        cols = [(flip(v),flip(u),c,w) for u,v,c,w in cols]
    budget = [0]+[unit*unit]*(n+1)
    for j in range(steps+1):
        state = march(n+2,cols,budget,1)
        times = state[0]
        if times[1] is None or j==steps:
            break
        flow,rate = backward(cols,state,[0,F]+[0]*n,1)
        budget = [(t+round(t*r)+1)//2 for t,r in zip(budget,rate)]
    top = 1+max(t for t in times if t is not None)
    lev = [int(t if t is not None else top) for t in times[2:]]
    return [-t for t in lev] if reverse else lev
