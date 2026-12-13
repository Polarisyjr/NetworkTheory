"""High-weight transshipment on the cycle core. Uncapacitated, nonnegative.
The unbalanced-set promise is needed only to infer tree support. Vertex
names 0..n-1. Each edge has its own position, including parallel edges.
"""
from collections import deque


def reduce_core(d,edges,*,kernel=None):
    n = len(d)
    assert n>0 and sum(d)==0
    adj = [set() for _ in range(n)]
    for i,(u,v) in enumerate(edges):
        assert 0<=u<n and 0<=v<n
        if u!=v:
            adj[u].add(i)
            adj[v].add(i)

    def other(i,v):
        a,b = edges[i]
        return a+b-v

    # Permit a disconnected high graph if each component is balanced.
    left = set(range(n))
    while left:
        part = [left.pop()]
        for u in part:
            for i in adj[u]:
                v = other(i,u)
                if v in left:
                    left.remove(v)
                    part.append(v)
        value = sum(d[u] for u in part)
        if value:
            return None, set(part) if value>0 else set(range(n))-set(part), 0

    f = [0]*len(edges)
    rem = list(d)
    leaves = deque(v for v in range(n) if len(adj[v])==1)
    peeled = []

    def expand(side):
        for u,v in reversed(peeled):
            if v in side:
                side.add(u)
        return side

    while leaves:
        u = leaves.popleft()
        if not adj[u]:
            continue
        i = adj[u].pop()
        v = other(i,u)
        adj[v].remove(i)
        f[i] = rem[u] if edges[i][0]==u else -rem[u]
        if f[i]<0:
            side = expand({u})
            return None, side if rem[u]>0 else set(range(n))-side, 0
        rem[v] += rem[u]
        rem[u] = 0
        peeled.append((u,v))
        if len(adj[v])==1:
            leaves.append(v)

    ends = {u for u in range(n) if len(adj[u])>2}
    # Each remaining edge occurs in exactly one maximal chain. For a cycle
    # without a branch vertex choose one endpoint and return to it.
    paths = []
    for a in sorted(ends)+list(range(n)):
        while adj[a]:
            verts,row = [a],[]
            prefix = 0
            lows,highs = [],[]
            while True:
                v = verts[-1]
                i = adj[v].pop()
                u = other(i,v)
                adj[u].remove(i)
                sign = 1 if v==edges[i][0] else -1
                (lows if sign==1 else highs).append((-prefix,len(row)))
                row.append((i,sign,prefix))
                verts.append(u)
                if u in ends or u==a:
                    break
                prefix += rem[u]
            lo,il = max(lows) if lows else (None,None)
            hi,ih = min(highs) if highs else (None,None)
            if lo is not None and hi is not None and lo>hi:
                mid = set(verts[min(il,ih)+1:max(il,ih)+1])
                side = expand(mid)
                return None,side if il<ih else set(range(n))-side,0
            # Anchor at a finite endpoint, orient the residual interval
            # toward the other endpoint. Infinity is represented by None.
            if lo is not None:
                anchor,way = lo,1
            else:
                anchor,way = hi,-1
            cap = hi-lo if lo is not None and hi is not None else None
            rem[a] -= anchor
            rem[u] += anchor+prefix
            paths.append((verts,row,il,ih,anchor,way,cap))
    terminal = {x for p,*_ in paths for x in (p[0],p[-1])}
    assert sum(rem[u] for u in terminal)==0
    demand = {u:rem[u] for u in terminal}
    total = sum(max(x,0) for x in demand.values())
    bounds,arcs = [],[]
    for p,_,il,ih,anchor,way,cap in paths:
        arcs.append((p[0],p[-1]) if way>0 else (p[-1],p[0]))
        bounds.append(total+1 if cap is None else cap)
    if kernel is None:
        x,cut = solve(demand,arcs,bounds,[p[-1] for p in paths])
    else:
        # For original supply on the two-choice graph any feasible
        # integral solution is sufficient, even with cyclic support.
        x,cut = kernel(demand,arcs,bounds,[p[-1] for p in paths]),None
        if x is None:
            return None,None,len(paths)
    if cut is not None:
        result = set(cut)
        for p,_,il,ih,_,_,_ in paths:
            a,b = p[0] in cut,p[-1] in cut
            if a and b:
                result.update(p)
            elif a:
                assert ih is not None
                result.update(p[:ih+1])
            elif b:
                assert il is not None
                result.update(p[il+1:])
        return None,expand(result),len(paths)
    for val,(_,row,_,_,start,way,_) in zip(x,paths):
        for i,sign,offset in row:
            f[i] = sign*(start+way*val+offset)
    return f,None,len(paths)


def solve(d,arcs,cap,real):
    # A slow small-kernel oracle. Saturated artificial bounds are never
    # used by an augmentation. Remove cycles using only true bounds.
    adj = {v:[] for v in d}
    for i,(u,v) in enumerate(arcs):
        adj[u].append((v,i,1))
        adj[v].append((u,i,-1))
    x = [0]*len(arcs)
    y = dict(d)
    while any(z>0 for z in y.values()):
        order = [v for v in y if y[v]>0]
        prev = dict.fromkeys(order)
        for v in order:
            if y[v]<0:
                break
            for w,i,s in adj[v]:
                if w not in prev and (x[i]<cap[i] if s>0 else x[i]>0):
                    prev[w] = v,i,s
                    order.append(w)
        else:
            return None,set(prev)
        t = v
        a = -y[t]
        path = []
        while prev[v]:
            v,i,s = prev[v]
            path.append((i,s))
            a = min(a,cap[i]-x[i] if s>0 else x[i])
        a = min(a,y[v])
        y[v] -= a
        y[t] += a
        for i,s in path:
            x[i] += a*s
    # Basic solution: cancel cycles of strictly interior intervals. Push
    # in a direction that decreases at least one residual arc.
    while True:
        forest = {v:[] for v in d}
        for i,(a,b) in enumerate(arcs):
            if not x[i] or x[i]==real[i]:
                continue
            prev,order = {a:None},[a]
            for v in order:
                for u,j,s in forest[v]:
                    if u not in prev:
                        prev[u] = v,j,s
                        order.append(u)
            if b not in prev:
                forest[a].append((b,i,1))
                forest[b].append((a,i,-1))
                continue
            cycle = [(i,-1)]
            while prev[b]:
                b,j,s = prev[b]
                cycle.append((j,s))
            step = min(x[j] if s<0 else real[j]-x[j] for j,s in cycle if s<0 or real[j] is not None)
            for j,s in cycle:
                x[j] += step*s
            break
        else:
            return x,None


def query(n,arcs,p,d,c,h,w,scale,lam,A,r,V):
    """M101 high-edge alternative. Integer tick quantities h,w,lam share scale.
    Assumes the cache/dual, price and shift promises. Outputs a positive
    side, an independently verified answer or an early-stage feasible basis.
    """
    from tight_tree import decode
    m = len(c)
    assert lam%4==0 and scale>0 and lam>0
    high = [j for j in range(m) if 4*m*w[j]>=lam]
    f,side,k = reduce_core(d,[(c[i][0],c[i][1]) for i in high])
    if side is not None:
        inside = sum(h[i] for i in high if c[i][0] not in side and c[i][1] in side)
        return 'cut',(side,2*inside+lam//4),k
    tree = [i for i,x in zip(high,f) if x]
    assert len(tree)==len(d)-1
    L = (16*m*scale+lam-1)//lam
    if A<=V+(len(d)-1)*max(V,L)+len(d)*r:
        return 'early',tree,k
    answer = decode(n,arcs,0,n-1,p,c,tree)
    assert answer is not None
    return 'flow',answer,k


def threshold(m,r):
    assert m>=1 and r>=64*m
    lo,hi = 0,m
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**3<m:
            lo=mid
        else:
            hi=mid
    return hi,r*hi//(64*m)


def early(n,arcs,p,d,c,T,y,r):
    """Try the sparse low-slack set. No oracle and no knowledge of the optimum."""
    from tight_tree import decode
    k,L = threshold(len(c),r)
    chosen = [i for i,(u,v,w) in enumerate(c) if T*w-y[u]+y[v]<=T*L]
    if len(chosen)>len(d)-1+k:
        return 'large',None
    f,side,size = reduce_core(d,[(c[i][0],c[i][1]) for i in chosen])
    if side is not None:
        return 'infeasible',None
    tree = [i for i,x in zip(chosen,f) if x]
    ans = decode(n,arcs,0,n-1,p,c,tree)
    return 'checked' if ans is not None else 'rejected',ans


def bottleneck(n,arcs,K,rng):
    """Reduction in section 9. Input original source 0 and sink n-1.
    Construct prices and call the high-arc routine without knowing feasibility.
    """
    from chain_last import prices
    from deficit import mass
    assert 1<=K<=sum(c for u,v,c in arcs) and all(c>0 for u,v,c in arcs)
    augmented = list(arcs)+[(n-1,n,K)]
    p,d,c,S = prices(n+1,augmented,rng)
    N,m,D = len(d),len(c),mass(d)
    U = sum(v for _,_,v in augmented)
    assert N>=8 and D==2*N*U+n+1
    r = 8<<(m-1).bit_length()
    A = 1+r*(N-1)*D
    M = 4*U+1
    y = [A*M]*n+[(M-1)*A]+[(M-2)*A]*(len(augmented)+1)+[0]
    T = S**48
    need = (32*m*T+r*D-1)//(r*D)
    lam = 1<<(need-1).bit_length()
    assert 32*m*T<=lam*r*D<64*m*T
    assert T//(S**4)<=lam<=T*S**8
    assert lam*(A-r*N)>(N-1)*16*m*T
    h,w = [],[]
    for i,(u,v,z) in enumerate(c):
        s = z-y[u]+y[v]
        h.append(T//s)
        w.append(1<<(h[-1]-1).bit_length())
        tight = i<2*len(arcs) or i-2*len(arcs) in (0,2,3) or (u<n and v==N-1)
        assert (1<=s<=r)==tight and (4*m*w[-1]>=lam)==tight
    return query(n+1,augmented,p,d,c,h,w,T,lam,A,r,0)
