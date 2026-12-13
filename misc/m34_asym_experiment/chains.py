"""Compress undirected degree-two chains, retaining both aggregate directions."""
from m34 import check
from ladder import unpaired


def compress(n, edges):
    adj = [set() for _ in range(n)]
    arcs = {}
    for i,(u,v,c) in enumerate(edges):
        if u == v or not c:
            continue
        adj[u].add(v)
        adj[v].add(u)
        arcs.setdefault((u,v),[]).append(i)
    live = [0]+[v for v in range(1,n-1) if len(adj[v]) != 2]+[n-1]
    ids = {v:i for i,v in enumerate(live)}
    reduced, back = [], []
    seen = set()
    for u in live:
        for v in sorted(adj[u]):
            if (u,v) in seen:
                continue
            a,b = u,v
            path = []
            while True:
                path.append((a,b))
                seen.add((a,b))
                seen.add((b,a))
                if b in ids:
                    break
                a,b = b,next(w for w in adj[b] if w != a)
            if b == u:
                continue
            for start,end,chain in ((u,b,path),(b,u,[(y,x) for x,y in reversed(path)])):
                bundles = [arcs.get(e,[]) for e in chain]
                cap = min(sum(edges[j][2] for j in group) for group in bundles)
                if cap:
                    reduced.append((ids[start],ids[end],cap))
                    back.append(bundles)
    return len(live),reduced,back


def expand(edges,back,flow):
    assert len(flow) == len(back)
    out = [0]*len(edges)
    for bundles,amount in zip(back,flow):
        for group in bundles:
            left = amount
            for j in group:
                take = min(edges[j][2],left)
                out[j] = take
                left -= take
            assert left == 0
    return out


def chain_oracle(n,graph,H):
    edges = graph[:-1]
    count,small,back = compress(n,edges)
    if count < n:
        candidate = unpaired(count,small+[(count-1,0,graph[-1][2])],H)
        if candidate is not None:
            out = expand(edges,back,candidate[:-1])
            assert check(n,edges,out) == candidate[-1]
            return out+[candidate[-1]]
    return unpaired(n,graph,H)
