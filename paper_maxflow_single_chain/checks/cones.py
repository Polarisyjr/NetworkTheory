"""M113. Weighted star recursion using integral lengths. Keep parallel IDs."""
from collections import Counter
from heapq import heappop, heappush


def parameters(n, edges):
    p = len(edges)
    lo = min(c for _,_,c in edges)
    hi = max(c for _,_,c in edges)
    assert lo>0 and all(hi%c==0 for _,_,c in edges)
    D = 4*(2*n*(p+1)*(hi//lo)).bit_length()
    b = (4*p).bit_length()
    return D,b,8*(6+32*b*D)*D


def ranked_parameters(n, edges):
    D, b, _ = parameters(n, edges)
    return D, b, 48*D + 256*D*b.bit_length()*(D+b-1)


def cones(n, edges, weights, audit=False, ranked=False, record=None):
    """Return original edge indices. Optionally emit ranked splits in preorder."""
    if record is not None and not ranked:
        raise ValueError('Records use the ranked stopping rule')
    p = len(edges)
    assert n>=2 and len(weights)==p and min(weights)>0
    D,b,P = parameters(n,edges)
    cmax = max(c for _,_,c in edges)
    W = sum(weights)
    unit = W*cmax
    H = b.bit_length()

    def rank(v):
        assert v >= unit
        return (v//unit).bit_length()-1

    if ranked:
        P = ranked_parameters(n, edges)[2]
    length = [(p*w+W)*(cmax//c) for w,(_,_,c) in zip(weights,edges)]
    stat = Counter()

    def split(V, ids, root, k):
        if len(V)<=1:
            return []
        assert k>0
        stat['levels'] = max(stat['levels'],D-k+1)
        stat['parts'] += 1
        adj = {u:[] for u in V}
        mass = dict.fromkeys(V,0)
        total = 0
        for e in ids:
            i,j,c = edges[e]
            assert i!=j
            adj[i].append((j,e,c))
            adj[j].append((i,e,c))
            mass[i] += c*length[e]
            mass[j] += c*length[e]
            total += c*length[e]
        dist, parent = {root:0},{}
        heap = [(0,root)]
        order = []
        while heap:
            t,u = heappop(heap)
            if t!=dist[u]:
                continue
            order.append(u)
            for v,e,_ in adj[u]:
                z = t+length[e]
                if v not in dist or z<dist[v]:
                    dist[v] = z
                    parent[v] = u,e
                    heappush(heap,(z,v))
        assert len(order)==len(V)
        R = dist[order[-1]]
        center = set()
        boundary = idx = 0
        # r is three times the ball threshold.
        r = R
        while True:
            while idx<len(order) and 3*dist[order[idx]]<=r:
                u = order[idx]
                idx += 1
                center.add(u)
                for v,_,c in adj[u]:
                    boundary += -c if v in center else c
            if R*boundary<=6*total:
                break
            r = 3*dist[order[idx]]
            assert 2*r<=3*R
        if ranked:
            start = rank(2*total)
            assert start < b
            # A vertex in a cone pays at most one plus its rank drop.
            payment = 0
            if audit:
                allowance = 2*total*(k+start)
        free = set(V)-center
        sets,roots,links = [center],[root],[]
        if record is not None:
            searches = []
        for x in order[1:]:
            if x not in free or parent[x][0] not in center:
                continue
            a,e0 = parent[x]
            links.append(e0)
            if 3*dist[x]>r+R:
                stat['long_bridge'] += 1
            S = set()
            heap = [(0,x)]
            red = {x:0}
            if record is not None:
                seq, pred = [], {}
            boundary = vol = 0
            if ranked and audit:
                area = Counter()
            while True:
                t = heap[0][0]
                assert 4*D*t<=R
                while heap and heap[0][0]==t:
                    _,u = heappop(heap)
                    if u in S:
                        continue
                    S.add(u)
                    if record is not None:
                        seq.append(u)
                    vol += mass[u]
                    for v,e,c in adj[u]:
                        if v not in free:
                            continue
                        boundary += -c if v in S else c
                        z = t+length[e]+dist[u]-dist[v]
                        assert z>=t
                        if v not in red or z<red[v]:
                            red[v] = z
                            if record is not None:
                                pred[v] = u,e
                            heappush(heap,(z,v))
                if ranked:
                    level = rank(vol)
                    delta = start-level
                    group = 1 << ((delta+1).bit_length()-1)
                    factor = H*group
                    stat['drop_'+str(delta)] += 1
                else:
                    factor = b
                if R*boundary<=16*D*factor*vol:
                    if ranked:
                        payment += group*vol
                        if audit:
                            allowance -= group*vol
                    break
                if ranked and k == D:
                    stat['top_grow'] += 1
                stat['grow'] += 1
                while heap and heap[0][1] in S:
                    heappop(heap)
                assert heap
                if ranked and audit:
                    area[level] += (heap[0][0]-t)*boundary
                    assert area[level] <= 4*(unit<<level)
            if record is not None:
                searches.append((tuple(seq), {u:red[u] for u in seq},
                                 {u:pred[u] for u in seq if u!=x}))
            free.difference_update(S)
            sets.append(S)
            roots.append(x)
        assert not free
        lab = {v:i for i,S in enumerate(sets) for v in S}
        rows = [[] for _ in sets]
        cut = 0
        for e in ids:
            u,v,c = edges[e]
            if lab[u]==lab[v]:
                rows[lab[u]].append(e)
            else:
                cut += c
        if ranked:
            assert R*cut <= 6*total+16*D*H*payment
            if audit:
                for row in rows:
                    mass2 = 2*sum(edges[e][2]*length[e] for e in row)
                    if mass2:
                        allowance -= mass2*(k-1+rank(mass2))
                assert allowance >= 0
            stat['separated'] += 4*R*cut
        else:
            assert R*cut<=(6+32*b*D)*total
        if record is not None:
            record(dict(root=root, order=tuple(order), dist=dist.copy(),
                        parent=parent.copy(), r=r, parts=tuple(map(frozenset,sets)),
                        bridges=tuple(links), searches=tuple(searches)))
        for S,row,x in zip(sets,rows,roots):
            links.extend(split(S,row,x,k-1))
        if audit:
            assert len(links)==len(V)-1
            tree = {u:[] for u in V}
            for e in links:
                u,v,_ = edges[e]
                tree[u].append((v,length[e]))
                tree[v].append((u,length[e]))
            path = {root:0}
            todo = [root]
            for u in todo:
                assert 0<=D*(path[u]-dist[u])<=k*R
                for v,l in tree[u]:
                    if v not in path:
                        path[v] = path[u]+l
                        todo.append(v)
            assert set(path)==set(V)
            if ranked:
                # M161 charges two walks through this center for each
                # newly separated edge. Overlap need not be cancelled.
                routed = sum(c*(path[u]+path[v]) for u,v,c in (edges[e] for e in ids)
                             if lab[u]!=lab[v])
                assert routed <= 4*R*cut
                stat['routed'] += routed
        return links

    tree = split(range(n),range(p),0,D)
    if ranked:
        assert stat['separated'] <= P*p*unit
        if audit:
            exact = sum(length[e]*u for e,u in loads(n,edges,tree).items())
            assert exact <= stat['routed'] <= stat['separated']
            stat['overlap'] = stat['routed']-exact
    return tree,stat


def loads(n, edges, tree):
    """Fundamental cuts via binary lifting and postorder accumulation."""
    adj = [[] for _ in range(n)]
    for e in tree:
        i,j,_ = edges[e]
        adj[i].append((j,e))
        adj[j].append((i,e))
    par,depth,edge = [-1]*n,[0]*n,[-1]*n
    par[0] = 0
    order = [0]
    for u in order:
        for v,e in adj[u]:
            if par[v]<0:
                par[v],depth[v],edge[v] = u,depth[u]+1,e
                order.append(v)
    assert len(order)==n and len(tree)==n-1
    up = [par]
    for _ in range(n.bit_length()):
        a = up[-1]
        up.append([a[x] for x in a])

    def lca(u,v):
        if depth[u]<depth[v]:
            u,v = v,u
        for a in reversed(up):
            if depth[a[u]]>=depth[v]:
                u = a[u]
        if u==v:
            return u
        for a in reversed(up):
            if a[u]!=a[v]:
                u,v = a[u],a[v]
        return par[u]

    delta = [0]*n
    for u,v,c in edges:
        delta[u] += c
        delta[v] += c
        delta[lca(u,v)] -= 2*c
    cap = {}
    for v in reversed(order[1:]):
        cap[edge[v]] = delta[v]
        delta[par[v]] += delta[v]
    assert delta[0]==0
    return cap
