"""M101. Reduce to a positive-cost uncapacitated dual. Exact extraction by tight tree."""
from deficit import div,mass


def prepare(n,a,s,t,rng,jitter=True):
    assert n>=2 and s!=t and all(0<=x<n and 0<=y<n and c>=0 for x,y,c in a)
    U = sum(c for x,y,c in a)
    pairs = list(a)+[(t,s,U)]
    root = n+len(pairs)
    b = [0]*(root+1)
    cost = []
    for i,(x,y,c) in enumerate(pairs):
        b[y] += c
        b[n+i] = -c
        cost.extend([(x,n+i,1 if i==len(a) else 2),(y,n+i,2)])
    for i in range(root):
        cost.extend([(i,root,4*U+1),(root,i,4*U+1)])
    L = root+1
    d = [L*v+1 for v in b[:-1]]+[-root]
    R = 8*len(cost)
    A = 1+R*(len(d)-1)*mass(d)
    c = [(x,y,A*w+(rng.randint(1,R) if jitter else 0)) for x,y,w in cost]
    return b,d,c


def rounding(d,y,Q):
    q = [z//Q for z in y]
    best = cur = sum(a*b for a,b in zip(d,q))
    split = Q
    group = {}
    for i,z in enumerate(y):
        group.setdefault(z%Q,[]).append(i)
    for rem in sorted(group,reverse=True):
        if not rem:
            continue
        cur += sum(d[i] for i in group[rem])
        if cur>best:
            best,split = cur,rem
    return [u+int(z%Q>=split) for u,z in zip(q,y)]


def tree_flow(b,c,I):
    if len(I)!=len(b)-1:
        return None
    r = b.copy()
    adj = [[] for v in b]
    for e in I:
        x,y,_ = c[e]
        adj[x].append((y,e,1))
        adj[y].append((x,e,-1))
    root = len(b)-1
    order = [root]
    par = {root:None}
    for v in order:
        for u,e,s in adj[v]:
            if u not in par:
                par[u] = v,e,-s
                order.append(u)
    if len(order)!=len(b):
        return None
    x = [0]*len(c)
    for u in reversed(order[1:]):
        v,e,s = par[u]
        x[e] = s*r[u]
        r[v] += r[u]
    if r[root] or min(x)<0:
        return None
    return x


def extract(n,a,s,t,b,d,c,y,Q=1):
    if len(y)!=len(d) or Q<=0:
        return None
    z = rounding(d,y,Q)
    if any(z[u]-z[v]>w for u,v,w in c):
        return None
    tight = [i for i,(u,v,w) in enumerate(c) if z[u]-z[v]==w]
    return decode(n,a,s,t,b,c,tight)


def from_slack(n, a, s, t, b, c, y, Q=1, gap=1):
    if len(y) != len(b) or Q <= 0 or gap <= 0:
        return None
    I = [e for e, (u,v,w) in enumerate(c) if 2*(Q*w-y[u]+y[v]) < Q*gap]
    return decode(n,a,s,t,b,c,I)


def decode(n,a,s,t,b,c,tight):
    f = tree_flow(b,c,tight)
    if f is None:
        return None
    return verify_transport(n,a,s,t,f)


def verify_transport(n,a,s,t,f):
    x = f[:2*len(a):2]
    F = f[2*len(a)]
    if div(n,a,x)!=[F*((i==s)-(i==t)) for i in range(n)]:
        return None
    adj = [[] for _ in range(n)]
    for flow,(u,v,w) in zip(x,a):
        if not 0<=flow<=w:
            return None
        if flow<w:
            adj[u].append(v)
        if flow:
            adj[v].append(u)
    S,order = {s},[s]
    for u in order:
        for v in adj[u]:
            if v not in S:
                S.add(v)
                order.append(v)
    if t in S or F!=sum(w for u,v,w in a if u in S and v not in S):
        return None
    return F,x,S
