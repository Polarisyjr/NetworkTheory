"""Exact repair between unmatched endpoints of two independently solved shores."""
from collections import defaultdict
from blocking import block
from deficit import div


def subtransport(n,edges,flow,supply,demand,take,give):
    """Select the requested sources, then the requested sinks. Endpoints may coincide."""
    assert all(0<=x<=y for x,y in zip(take,supply))
    assert all(0<=x<=y for x,y in zip(give,demand))
    assert div(n,edges,flow)==[a-b for a,b in zip(supply,demand)]
    s,t = n,n+1
    active,ids = [],[]
    for i,((u,v,c),z) in enumerate(zip(edges,flow)):
        assert 0<=z<=c
        if z:
            active.append((u,v,z))
            ids.append(i)
    for u,z in enumerate(take):
        if z:
            active.append((s,u,z))
            ids.append(None)
    end = len(active)
    for u,z in enumerate(give):
        if z:
            active.append((u,t,z))
            ids.append(None)
    other = len(active)
    for u,(z,a) in enumerate(zip(give,demand)):
        if a>z:
            active.append((u,t,a-z))
            ids.append(None)
    target = sum(take)
    if not target:
        return [0]*len(flow),[0]*n,[0]*n
    value,raw = block(n+2,active,s,t,target)
    assert value==target
    count = sum(raw[end:other])
    assert count>=target-sum(demand)+sum(give)
    result,used,received = [0]*len(flow),[0]*n,[0]*n
    if count:
        order = [i for i in range(other) if raw[i]]
        rev = [(active[i][1],active[i][0],raw[i]) for i in order]
        val,moves = block(n+2,rev,t,s,count)
        assert val==count
        for i,z in zip(order,moves):
            u,v,_ = active[i]
            if u==s:
                used[v] += z
            elif v==t:
                received[u] += z
            else:
                result[ids[i]] = z
    assert sum(used)==sum(received)==count
    assert div(n,edges,result)==[a-b for a,b in zip(used,received)]
    return result,used,received


def extend(n,edges,pseudo,A,B,P,Q,warm,value):
    """Lift any better feasible parent flow to a repair between P and Q."""
    s,t = 0,n-1
    r,origin,diff = [],[],[]
    for i,((u,v,c),x,y) in enumerate(zip(edges,pseudo,warm)):
        if x<c:
            r.append((u,v,c-x))
            origin.append((i,1))
            diff.append(max(0,y-x))
        if x:
            r.append((v,u,x))
            origin.append((i,-1))
            diff.append(max(0,x-y))
    base = A-sum(P)
    assert base==B-sum(Q) and value<=min(A,B)
    init,used,received = [0]*len(r),[0]*n,[0]*n
    if value>base:
        supply,demand = P[:],Q[:]
        supply[t] += B-value
        demand[s] += A-value
        init,used,received = subtransport(n,r,diff,supply,demand,P,Q)
        assert sum(used)>=value-base
    for v,z in enumerate(P):
        if z:
            r.append((n,v,z))
            origin.append(None)
            init.append(used[v])
    for v,z in enumerate(Q):
        if z:
            r.append((v,n+1,z))
            origin.append(None)
            init.append(received[v])
    return r,origin,init,sum(used)


def cone_parts(n,r,x,bands):
    """Trim the residual network *after* the initial repair. Split off s,t."""
    s,t = n,n+1
    adj = [[] for _ in range(n+2)]
    rev = [[] for _ in range(n+2)]
    arcs = []
    for i,((a,b,c),z) in enumerate(zip(r,x)):
        for u,v,w,sign in ((a,b,c-z,1),(b,a,z,-1)):
            if w and u!=t and v!=s:
                assert u!=s or v!=t
                adj[u].append(v)
                rev[v].append(u)
                arcs.append((u,v,w,i,sign))

    def search(src,graph):
        stack = [src]
        dist = {src:0}
        for v in stack:
            for u in graph[v]:
                if u not in dist:
                    stack.append(u)
                    dist[u] = dist[v]+1
        return dist

    left = search(s,adj)
    if t not in left:
        return
    right = search(t,rev)
    radius = 2*left[t] if bands else None
    selected = []
    undirected = defaultdict(list)
    for row in arcs:
        u,v = row[:2]
        if u not in left or v not in right:
            continue
        if radius is not None and left[u]+1+right[v]>radius:
            continue
        selected.append(row)
        if u!=s:
            undirected[u]
        if v!=t:
            undirected[v]
        if u!=s and v!=t:
            undirected[u].append(v)
            undirected[v].append(u)
    root = {}
    for v in undirected:
        if v in root:
            continue
        root[v] = v
        queue = [v]
        for a in queue:
            for b in undirected[a]:
                if b not in root:
                    root[b] = v
                    queue.append(b)
    groups = defaultdict(list)
    for row in selected:
        u,v = row[:2]
        groups[root[v if u==s else u]].append(row)
    for rows in groups.values():
        idx = {s:0}
        for u,v,*_ in rows:
            if u!=s:
                idx.setdefault(u,len(idx))
            if v!=t:
                idx.setdefault(v,len(idx))
        idx[t] = len(idx)
        yield left[t],radius,len(idx),[(idx[u],idx[v],w) for u,v,w,i,sign in rows],rows


def repair(n,g,pseudo,A,B,P,Q,warm,value,advance,stats,bands,mutual):
    base = A-sum(P)
    assert base==B-sum(Q)
    assert div(n,g,pseudo)==[A*(i==0)-B*(i==n-1)-p+q
                            for i,(p,q) in enumerate(zip(P,Q))]
    if base==min(A,B) and value==base:
        return warm,value,[]
    r,origin,x,init = extend(n,g,pseudo,A,B,P,Q,warm,value)
    assert div(n+2,r,x)==[0]*n+[init,-init]
    stats['seeded'] += int(init>0)
    stats['predicted'] += int(base>value)
    amount = init
    records = []
    last = 0
    while True:
        stats['filter'] += n+len(r)
        parts = list(cone_parts(n,r,x,bands))
        if not parts:
            break
        assert parts[0][0]>last
        last = parts[0][1] or n+2
        stats['bands'] += 1
        for _,radius,size,edges,rows in parts:
            y = [0]*len(edges)
            phases = []
            f,cut = advance(size,edges,y,0,phases,None,stats,radius,mutual)
            assert f and (radius is not None or cut is not None)
            for (_,_,_,i,sign),z in zip(rows,y):
                x[i] += sign*z
            amount += f
            records.append((size,len(rows),phases))
            stats['pieces'] += 1
            stats['kernel'] += (size+len(rows))*len(phases)
            stats['max_piece'] = max(stats['max_piece'],len(phases))
    assert div(n+2,r,x)==[0]*n+[amount,-amount]
    if base+amount==value:
        return warm,value,records
    used = [0]*n
    received = [0]*n
    out = pseudo[:]
    for (a,b,c),key,z in zip(r,origin,x):
        assert 0<=z<=c
        if a==n:
            used[b] += z
        elif b==n+1:
            received[a] += z
        else:
            i,sign = key
            out[i] += sign*z
    supply = [q-z for q,z in zip(Q,received)]
    demand = [p-z for p,z in zip(P,used)]
    take,give = [0]*n,[0]*n
    take[0] = A
    give[-1] = B
    supply[0] += A
    demand[-1] += B
    result,src,dst = subtransport(n,g,out,supply,demand,take,give)
    assert src[0]==dst[-1]==base+amount>=value
    return result,src[0],records
