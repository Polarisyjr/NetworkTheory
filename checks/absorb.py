"""M89. One bounded integer Laplacian test at the first ordinary stall."""
from collections import deque


def least(n,arcs,need,root,bound):
    """Least nonnegative labels up to bound with Lx >= need off root."""
    assert bound>=0 and 0<=root<n
    adj = [[] for _ in range(n)]
    degree = [0]*n
    for u,v,w in arcs:
        if u==v:
            continue
        assert w>=0
        adj[u].append((v,w))
        adj[v].append((u,w))
        degree[u] += w
        degree[v] += w
    x = [0]*n
    rhs = list(need)
    queue = deque(i for i in range(n) if i!=root and rhs[i]>0)
    pending = [i!=root and rhs[i]>0 for i in range(n)]
    while queue:
        v = queue.popleft()
        pending[v] = False
        if not degree[v] or rhs[v]>bound*degree[v]:
            return None
        new = (rhs[v]+degree[v]-1)//degree[v]
        assert new>x[v]
        delta = new-x[v]
        x[v] = new
        for u,w in adj[v]:
            rhs[u] += w*delta
            if u!=root and not pending[u] and rhs[u]>x[u]*degree[u]:
                pending[u] = True
                queue.append(u)
    return x


def projected(C,arcs,h,s,err,hot,J,beta):
    """Use all root children as the quotient blocks, including cold ones."""
    r = len(C.parent)-1
    roots = [j for j in range(r) if C.parent[j]==r]
    if any(C.parent[j]!=r for j in hot):
        return False
    label = [None]*r
    for k,j in enumerate(roots):
        label[j] = k
    for i in range(r-1,-1,-1):
        if label[i] is None:
            label[i] = label[C.parent[i]]
    d = [err[j] for j in roots]
    assert sum(d)==0
    a = [(label[u],label[v],w) for (u,v,_),w in zip(arcs,h) if label[u]!=label[v]]
    t = least(len(d),a,[J*abs(y) for y in d],label[s],beta)
    return t is not None
