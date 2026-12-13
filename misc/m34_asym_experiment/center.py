"""Route both halves toward the midpoint of a shortest path. Check shared capacity."""
from m34 import check, order, sweep
from bridge import trim
from ladder import suffix
from chains import chain_oracle


def midpoint(n, edges):
    adj = [[] for _ in range(n)]
    for u,v,c in edges:
        if c:
            adj[u].append(v)
    queue = [0]
    prev = {0:None}
    for u in queue:
        if u == n-1:
            break
        for v in adj[u]:
            if v not in prev:
                queue.append(v)
                prev[v] = u
    if n-1 not in prev:
        return None
    path = [n-1]
    while path[-1]:
        path.append(prev[path[-1]])
    return None if len(path)<3 else path[len(path)//2]


def toward(n,edges,root,center,reverse):
    # Both endpoints are excluded as intermediate vertices.
    index = [root]+[u for u in range(n) if u not in (root,center)]+[center]
    labels = {v:i for i,v in enumerate(index)}
    g = []
    for u,v,c in edges:
        if reverse:
            u,v = v,u
        if n-1-root in (u,v):
            c = 0
        g.append((labels[u],labels[v],c))
    dag = suffix(n,g)
    seq = order(n,dag)
    x,_ = sweep(n,dag,seq)
    return x,check(n,g,x),seq,g


def via_center(n, graph, H):
    edges = graph[:-1]
    c = midpoint(n,edges)
    if c is None:
        return None
    pieces = [toward(n,edges,0,c,False),toward(n,edges,n-1,c,True)]
    total = min(graph[-1][2],pieces[0][1],pieces[1][1])
    if total < H:
        return None
    out = [0]*len(edges)
    for x,_,seq,g in pieces:
        pos = {v:i for i,v in enumerate(seq)}
        ed = [(pos[a],pos[b],w) for a,b,w in g]
        use = trim(n,ed,x,total)
        out = [a+b for a,b in zip(out,use)]
    # Never assume independent halves fit together on a general input.
    if any(a>w for a,(_,_,w) in zip(out,edges)):
        return None
    assert check(n,edges,out)==total
    return out+[total]


def center_oracle(n,graph,H):
    x = via_center(n,graph,H)
    return x if x is not None else chain_oracle(n,graph,H)
