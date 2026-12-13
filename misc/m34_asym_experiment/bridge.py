"""Meet two independent capacity splits at a directed cut, then match greedily."""
from m34 import pack, order, check, sweep
from cuts import both


def plan(n, edges, seq, left):
    """Keep forward arcs, stopping each half at its first boundary vertex."""
    assert seq[0] == 0 and seq[-1] == n-1 and 0 in left and n-1 not in left
    rank = {v:i for i,v in enumerate(seq)}
    cross = [i for i,(u,v,c) in enumerate(edges) if c and u in left and v not in left]
    a = {edges[i][0] for i in cross}
    b = {edges[i][1] for i in cross}
    incoming = [[] for _ in seq]
    outgoing = [[] for _ in seq]
    for i,(u,v,c) in enumerate(edges):
        if not c or rank[u] >= rank[v]:
            continue
        if u in left and v in left and u not in a:
            outgoing[u].append(i)
            incoming[v].append(i)
        if u not in left and v not in left and v not in b:
            outgoing[v].append(i)
            incoming[u].append(i)
    return cross, incoming, outgoing


def bridge(n, edges, seq, left):
    cross, inc, out = plan(n, edges, seq, left)
    x = [0]*len(edges)
    avail = [0]*n
    root_limit = sum(edges[i][2] for i in cross)
    scan = [u for u in seq if u in left]+[u for u in reversed(seq) if u not in left]
    for v in scan:
        total = sum(edges[i][2] for i in out[v])
        supply = (root_limit+total if v in (0,n-1)
                  else sum(x[i] for i in inc[v]))
        avail[v] = supply
        if total:
            for i in out[v]:
                x[i] = min(total,supply)*edges[i][2]//total
    for i in cross:
        u,v,c = edges[i]
        x[i] = min(avail[u],avail[v],c)
        avail[u] -= x[i]
        avail[v] -= x[i]
    used = [0]*n
    for i in cross:
        u,v,_ = edges[i]
        used[u] += x[i]
        used[v] += x[i]
    for v in reversed(scan):
        if v in (0,n-1):
            continue
        needed = used[v]+sum(x[i] for i in out[v])
        for i in inc[v]:
            x[i] = min(needed,x[i])
            needed -= x[i]
        assert needed == 0
    return x


def joint_oracle(n, graph, H):
    edges = graph[:-1]
    seq = order(n, edges)
    rank = {u:i for i,u in enumerate(seq)}
    left = set(seq[:n//2])
    dag = [(u, v, c if rank[u]<rank[v] else 0) for u,v,c in edges]
    best = None
    for g in (dag, both(n, dag)):
        for f in (bridge(n, g, seq, left), sweep(n,g,seq)[0], sweep(n,g,seq,True)[0]):
            val = check(n, edges, f)
            if val >= H and (best is None or val > best[-1]):
                best = pack(n,graph,f)
    return best


def series_blocks(n, edges, seq):
    """Partition a DAG at positions not jumped over by any retained arc."""
    pos = {v:i for i,v in enumerate(seq)}
    rows = [[] for _ in seq]
    reach = list(range(n))
    for j, (u,v,c) in enumerate(edges):
        i, k = pos[u], pos[v]
        if c and i < k:
            rows[i].append((i,k,c,j))
            reach[i] = max(reach[i],k)
    start = high = 0
    for i in range(1,n):
        high = max(high,reach[i-1])
        if high <= i:
            local = [(u-start,v-start,c,j) for r in rows[start:i] for u,v,c,j in r]
            yield i-start+1, local
            start = i


def trim(n, ed, x, target):
    """Route exactly target within a given DAG flow in topological numbering."""
    out = [[] for _ in range(n)]
    for j,(u,v,_) in enumerate(ed):
        out[u].append((j,v))
    fresh = [0]*len(ed)
    supply = [target]+[0]*(n-1)
    for u in range(n-1):
        for j,v in out[u]:
            fresh[j] = min(supply[u],x[j])
            supply[u] -= fresh[j]
            supply[v] += fresh[j]
        assert supply[u] == 0
    assert supply[-1] == target
    return fresh


def series_flow(n, edges, seq):
    parts = []
    for k,local in series_blocks(n,edges,seq):
        ed = [(u,v,c) for u,v,c,_ in local]
        vs = list(range(k))
        best = [0]*len(ed)
        value = 0
        for g in (ed,both(k,ed)):
            for f in (bridge(k,g,vs,set(vs[:k//2])), sweep(k,g,vs)[0], sweep(k,g,vs,True)[0]):
                y = check(k,ed,f)
                if y > value:
                    best,value = f,y
        if not value:
            return [0]*len(edges)
        parts.append((k,local,ed,best,value))
    target = min(row[-1] for row in parts)
    x = [0]*len(edges)
    for k,local,ed,best,_ in parts:
        for item,f in zip(local,trim(k,ed,best,target)):
            x[item[-1]] = f
    return x


def series_oracle(n, graph, H):
    first = joint_oracle(n,graph,H)
    if first is not None:
        return first
    edges = graph[:-1]
    f = series_flow(n,edges,order(n,edges))
    val = check(n,edges,f)
    return pack(n,graph,f) if val >= H else None
