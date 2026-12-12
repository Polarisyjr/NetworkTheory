"""Signed, capacitated transshipment by shortest augmenting paths.

Return a positive violating side or a flow certificate in the input
orientation. Arbitrary hashable vertex/edge names, parallel arcs, loops.
"""
from collections import deque


def demand_cut(g, edges, J, numerator=1, denominator=1, audit=False):
    assert sum(g.values())==0 and J>0 and numerator>0 and denominator>0
    rest = {v:J*denominator*z for v,z in g.items()}
    adj = {v:[] for v in g}
    flow = {}
    cap = {}
    for e,(u,v,w) in edges.items():
        assert w>=0
        flow[e],cap[e] = 0,numerator*w
        if u!=v:
            adj[u].append((v,e,1))
            adj[v].append((u,e,-1))
    rounds = 0
    prev = {}
    while True:
        queue = deque(v for v in g if rest[v]>0)
        if not queue:
            assert all(z==0 for z in rest.values())
            return None,flow,rounds
        par = dict.fromkeys(queue)
        dist = dict.fromkeys(queue,0)
        end = None
        while queue:
            u = queue.popleft()
            if rest[u]<0 and end is None:
                end = u
                if not audit:
                    break
            for v,e,s in adj[u]:
                if v not in par and s*flow[e]<cap[e]:
                    par[v] = u,e,s
                    dist[v] = dist[u]+1
                    queue.append(v)
        if audit:
            assert all(d>=prev.get(v,0) for v,d in dist.items())
            prev = {v:dist.get(v,len(g)) for v in g}
        if end is None:
            side = set(par)
            assert sum(rest[u] for u in side)>0
            return side,flow,rounds
        amount = -rest[end]
        v = end
        path = []
        while par[v] is not None:
            u,e,s = par[v]
            amount = min(amount,cap[e]-s*flow[e])
            path.append((e,s))
            v = u
        amount = min(amount,rest[v])
        assert amount>0
        for e,s in path:
            flow[e] += s*amount
        rest[v] -= amount
        rest[end] += amount
        rounds += 1
        assert rounds<=len(g)*(1+2*len(edges))


def verify(g,edges,J,result,numerator=1,denominator=1):
    side,flow,_ = result
    rest = {u:J*denominator*z for u,z in g.items()}
    assert flow.keys()==edges.keys()
    for e,(u,v,w) in edges.items():
        assert abs(flow[e])<=numerator*w
        rest[u] -= flow[e]
        rest[v] += flow[e]
    if side is None:
        assert all(v==0 for v in rest.values())
        return
    assert side and side<g.keys()
    w = sum(w for u,v,w in edges.values() if (u in side)!=(v in side))
    slack = J*denominator*sum(g[u] for u in side)-numerator*w
    assert slack==sum(rest[u] for u in side)>0
