"""Find a terminal region that accepts every subset of its incoming capacity."""
from collections import deque
from blocking import block
from deficit import div
from local_reversal import solve as local
from tight_tree import verify_transport


def compress(n,g,s,t):
    # Try all sources in order of decreasing hop distance to t.
    adj = [[] for _ in range(n)]
    for u,v,c in g:
        adj[v].append(u)
    d = [n]*n
    d[t] = 0
    work = deque([t])
    while work:
        v = work.popleft()
        for u in adj[v]:
            if d[u]==n:
                d[u] = d[v]+1
                work.append(u)
    order = sorted((v for v in range(n) if v!=t),key=lambda v:-d[v])
    cap = sum(c for u,v,c in g)+1
    _,z = block(n+1,g+[(n,v,cap) for v in order],n,t,cap)
    x = z[:len(g)]
    b = div(n,g,x)
    assert all(b[v]>=0 for v in order)
    # Largest region containing t, excluding s, with no incoming residual.
    adj = [[] for _ in range(n)]
    for (u,v,c),f in zip(g,x):
        if f<c:
            adj[u].append(v)
        if f:
            adj[v].append(u)
    L = {s:0}
    queue = [s]
    for u in queue:
        for v in adj[u]:
            if v not in L:
                L[v] = len(L)
                queue.append(v)
    if t in L or len(L)==n-1:
        return n,g,s,t,None
    h = len(L)
    small,ids = [],[]
    for i,(u,v,c) in enumerate(g):
        if u in L:
            if v not in L:
                assert x[i]==c
            small.append((L[u],L.get(v,h),c))
            ids.append(i)
        elif v in L:
            assert not x[i]

    def recover(flow):
        y = [0]*len(g)
        total = 0
        for i,f in zip(ids,flow):
            y[i] = f
            if g[i][1] not in L:
                total += f
        if total:
            edges,origin = [],[]
            for i,(u,v,c) in enumerate(g):
                if v in L:
                    continue
                if u in L and y[i]:
                    edges.append((n,v,y[i]))
                    origin.append(None)
                if u not in L and x[i]:
                    edges.append((u,v,x[i]))
                    origin.append(i)
            value,out = block(n+1,edges,n,t,total)
            assert value==total
            for i,f in zip(origin,out):
                if i is not None:
                    y[i] = f
        return y
    return h+1,small,L[s],h,recover


def solve(n,g,s,t,*,rounds=1,stats=None,mode='pull',both=True):
    assert 0<=s<n and 0<=t<n and s!=t
    assert all(isinstance(c,int) and c>=0 for u,v,c in g)
    if stats is None:
        stats = {}
    orig = n,g,s,t
    ids = [i for i,(u,v,c) in enumerate(g) if c and u!=v and v!=s and u!=t]
    g = [g[i] for i in ids]
    restore = []
    stages = []
    for _ in range(rounds):
        before = n
        for reverse in range(1+int(both)):
            if reverse:
                g = [(v,u,c) for u,v,c in g]
                s,t = t,s
            n,g,s,t,fn = compress(n,g,s,t)
            if reverse:
                g = [(v,u,c) for u,v,c in g]
                s,t = t,s
            if fn is not None:
                restore.append(fn)
                stages.append((reverse,n,len(g)))
        if n==before:
            break
    stats.update(stages=stages,vertices=n,edges=len(g))
    F,x,cut,log = local(n,g,s,t,stats=stats,mode=mode,acyclic=True)
    stats['phases'] = len(log)
    for recover in reversed(restore):
        x = recover(x)
    n,g,s,t = orig
    y = [0]*(2*len(g))+[F]
    for i,f in zip(ids,x):
        y[2*i] = f
    ans = verify_transport(n,g,s,t,y)
    assert ans is not None
    return ans
