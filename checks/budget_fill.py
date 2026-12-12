"""One capped forward distribution, backwards trimming and exact repair."""
from budget_shore import distances,solve as compress_solve
from deficit import div,round_deficit
from local_reversal import solve as local
from tight_tree import verify_transport


def route(n,g,s,t,B):
    d = distances(n,g,t)
    forward = [[] for _ in range(n)]
    incoming = [[] for _ in range(n)]
    H = [0]*n
    for i,(u,v,c) in enumerate(g):
        if d[u]<n and d[u]==d[v]+1:
            forward[u].append(i)
            incoming[v].append(i)
            H[u] += c
    order = sorted((v for v in range(n) if d[v]<n),key=d.__getitem__)
    Q = 1<<(8*len(g)).bit_length()
    raw = [0]*len(g)
    mass = [0]*n
    mass[s] = B*Q
    for u in reversed(order):
        sent = min(mass[u],H[u]*Q)
        for i in forward[u]:
            _,v,c = g[i]
            raw[i] = sent*c//H[u]
            mass[v] += raw[i]
    # Discard all branches that did not reach t, preserving the dyadic value.
    need = [0]*n
    need[t] = mass[t]
    for v in order:
        if v==s:
            continue
        for i in incoming[v]:
            u,_,_ = g[i]
            raw[i] = min(raw[i],need[v])
            need[v] -= raw[i]
            need[u] += raw[i]
        assert not need[v]
    assert need[s]==mass[t]
    F = (mass[t]+Q-1)//Q
    demand = [F*((i==s)-(i==t)) for i in range(n)]
    x = round_deficit(n,g,raw,Q,demand) if F else [0]*len(g)
    assert div(n,g,x)==demand and all(0<=z<=c for (_,_,c),z in zip(g,x))
    return F,x,mass[t],Q


def solve(n,edges,s,t,*,repair=8,stats=None):
    assert 0<=s<n and 0<=t<n and s!=t and repair>=0
    assert all(isinstance(c,int) and c>=0 for u,v,c in edges)
    if stats is None:
        stats = {}
    ids = [i for i,(u,v,c) in enumerate(edges) if c and u!=v and v!=s and u!=t]
    g = [edges[i] for i in ids]
    B = min(sum(c for u,v,c in g if u==s),sum(c for u,v,c in g if v==t))
    F,x,num,Q = route(n,g,s,t,B)
    stats.update(bound=B,initial=F,dyadic=(num,Q),patch=0,fallback=0)
    if B-F>repair:
        stats['fallback'] = 1
        return compress_solve(n,edges,s,t,post=True,stats=stats)
    if B>F:
        residual,origin = [],[]
        for i,((u,v,c),z) in enumerate(zip(g,x)):
            if z<c:
                residual.append((u,v,c-z))
                origin.append((i,1))
            if z:
                residual.append((v,u,z))
                origin.append((i,-1))
        gain,y,cut,log = local(n,residual,s,t,acyclic=True,target=B-F)
        assert len(log)<=gain
        stats['patch'] = len(log)
        for (i,sign),z in zip(origin,y):
            x[i] += sign*z
        F += gain
    out = [0]*(2*len(edges))+[F]
    for i,z in zip(ids,x):
        out[2*i] = z
    result = verify_transport(n,edges,s,t,out)
    assert result is not None
    return result
