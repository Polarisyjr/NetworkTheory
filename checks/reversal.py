"""Blocking with one entrance toll per batch of reversed residual arcs."""
from collections import defaultdict
from blocking import block
from reference import distances
from deficit import div


def solve(n,edges,s,t,*,target=None,budget=None,stats=None):
    """Return (value, flow, min-cut source set or None, list of (distance,gain))."""
    assert s!=t and all(isinstance(c,int) and c>=0 for u,v,c in edges)
    upper = sum(c for u,v,c in edges if u==s)
    limit = upper+1 if target is None else target
    assert limit>=0
    # Each live parcel is indexed by original edge, orientation and internal toll.
    layers = [{(i,1,0):c for i,(u,v,c) in enumerate(edges)
               if c and v!=s and u!=t and u!=v}]
    flow = [0]*len(edges)
    value,log = 0,[]
    if stats is None:
        stats = {}
    stats.update(paid=0,peak=0,volume=0,restored=0)
    while value<limit:
        arcs = []
        size = n
        rem = [[0,0] for _ in edges]
        for j,layer in enumerate(layers):
            ids = {}
            for key,z in layer.items():
                i,sign,w = key
                u,v,c = edges[i]
                rem[i][sign<0] += z
                if sign<0:
                    u,v = v,u
                if not j:
                    arcs.append((u,v,z,w,j,key))
                    continue
                if v==s or u==t:
                    continue
                for b in (u,v):
                    if b not in ids:
                        ids[b] = size
                        arcs.append((b,size,upper+1,1,None,None))
                        arcs.append((size,b,upper+1,0,None,None))
                        size += 1
                arcs.append((ids[u],ids[v],z,w,j,key))
        for i,(u,v,c) in enumerate(edges):
            if v!=s and u!=t and u!=v:
                assert rem[i]==[c-flow[i],flow[i]]
        stats['volume'] += size+len(arcs)
        stats['peak'] = max(stats['peak'],size+len(arcs))
        a = distances(size,arcs,s)
        d = a[t]
        if d==size:
            cut = {i for i in range(n) if a[i]<size}
            assert value==sum(c for u,v,c in edges if u in cut and v not in cut)
            return value,flow,cut,log
        assert d<=2*(n-1) and (not log or d>log[-1][0])
        if budget is not None and len(log)>=budget:
            break
        b = distances(size,[(v,u,c,w,j,key) for u,v,c,w,j,key in arcs],t)
        tight = [e for e in arcs if a[e[0]]+e[3]+b[e[1]]==d]
        amount,moves = block(size,[e[:3] for e in tight],s,t,limit-value)
        new = defaultdict(int)
        for (u,v,c,w,j,key),z in zip(tight,moves):
            if not z or j is None:
                continue
            i,sign,_ = key
            x,y,_ = edges[i]
            if sign<0:
                x,y = y,x
                stats['restored'] += 1
            charge = max(0,a[x]-a[y])
            assert charge<=1
            stats['paid'] += charge
            layers[j][key] -= z
            if not layers[j][key]:
                del layers[j][key]
            new[i,-sign,charge] += z
            flow[i] += sign*z
        layers.append(new)
        value += amount
        log.append((d,amount))
        assert all(0<=z<=c for (_,_,c),z in zip(edges,flow))
        assert div(n,edges,flow)==[value*((i==s)-(i==t)) for i in range(n)]
    return value,flow,None,log
