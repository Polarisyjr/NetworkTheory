"""M94. Peel signed inequalities, then certify or separate via the residual network."""
from collections import deque,defaultdict
from dataclasses import dataclass


@dataclass
class Decision:
    flow: object
    coeff: object
    nodes: int
    pairs: int
    forced: int


def maxflow(n,links,demand):
    """Small integral transshipment by shortest augmenting paths, with a dual side."""
    s,t = n,n+1
    adj = [[] for _ in range(n+2)]
    def arc(u,v,c,d=0):
        x,y = [v,c,None],[u,d,None]
        x[2] = y
        y[2] = x
        adj[u].append(x)
        adj[v].append(y)
        return x
    record = [arc(*a) for a in links]
    need = 0
    for i,b in enumerate(demand):
        if b>0:
            need += b
            arc(s,i,b)
        elif b<0:
            arc(i,t,-b)
    assert sum(demand)==0
    while need:
        prev = [None]*(n+2)
        prev[s] = True
        queue = [s]
        for i in queue:
            if prev[t]:
                break
            for e in adj[i]:
                if e[1] and not prev[e[0]]:
                    prev[e[0]] = e
                    queue.append(e[0])
        if not prev[t]:
            return None,[int(bool(x)) for x in prev[:n]]
        path = []
        i = t
        while i!=s:
            e = prev[i]
            path.append(e)
            i = e[2][0]
        x = min(e[1] for e in path)
        for e in path:
            e[1] -= x
            e[2][1] += x
        need -= x
    return [link[2]-e[1] for link,e in zip(links,record)],None


def decide(C,arcs,free,z,bound,limit=None):
    """Find |q|<=free, |z-Aq|<=bound, or a separating cut of the tree plus chords."""
    n = len(C.parent)
    assert len(z)==len(bound)==n-1
    rem = list(z)
    ids = [[] for _ in z]
    room = [0]*len(z)
    cnt = [{-1:0,1:0} for _ in arcs]
    active = [{1,-1} for _ in z]
    val = [None if f else 0 for f in free]
    for e,path in enumerate(C.inc):
        if free[e]:
            for j,s in path:
                room[j] += free[e]
                ids[j].append((e,s))
                cnt[e][1] += 1
                cnt[e][-1] += 1
    queue = deque()
    def mark(j):
        for a in (1,-1):
            if a in active[j] and a*rem[j]+room[j]<=bound[j]:
                active[j].remove(a)
                queue.append((j,a))
    for j in range(len(z)):
        mark(j)
    forced = 0
    while queue:
        j,a = queue.popleft()
        for e,s in ids[j]:
            if val[e] is not None:
                continue
            sign = a*s
            cnt[e][sign] -= 1
            if cnt[e][sign]==0:
                val[e] = -sign*free[e]
                forced += 1
                for k,t in C.inc[e]:
                    rem[k] -= t*val[e]
                    room[k] -= free[e]
                    mark(k)
    # Contract precisely the tree edges with neither inequality left.
    block = [0]*n
    k = 1
    keep = []
    for i in reversed(range(n-1)):
        if active[i]:
            block[i] = k
            k += 1
            keep.append(i)
        else:
            block[i] = block[C.parent[i]]
    if limit is not None and k>limit:
        raise OverflowError('conflict size')
    demand = [0]*k
    for j in keep:
        demand[block[j]] += rem[j]
        demand[block[C.parent[j]]] -= rem[j]
    huge = 1+sum(abs(a) for a in demand)
    links = [(block[j],block[C.parent[j]],bound[j] if 1 in active[j] else huge,
              bound[j] if -1 in active[j] else huge) for j in keep]
    pairs = defaultdict(list)
    for e,(u,v,_) in enumerate(arcs):
        if val[e] is None:
            x,y = block[u],block[v]
            if x==y:
                val[e] = 0
            else:
                pairs[min(x,y),max(x,y)].append((e,1 if x<y else -1))
    for (x,y),lst in pairs.items():
        cap = sum(free[e] for e,s in lst)
        links.append((x,y,cap,cap))
    ans,cut = maxflow(k,links,demand)
    if cut is not None:
        coeff = [cut[block[j]]-cut[block[p]] for j,p in enumerate(C.parent[:-1])]
        left = sum(c*x for c,x in zip(coeff,z))
        cap = sum(abs(c)*b for c,b in zip(coeff,bound))
        cap += sum(f*abs(sum(coeff[j]*s for j,s in path)) for path,f in zip(C.inc,free))
        assert left>cap
        return Decision(None,coeff,k,len(pairs),forced)
    for f,lst in zip(ans[len(keep):],pairs.values()):
        for e,s in lst:
            a = max(-free[e],min(f,free[e]))
            val[e] = s*a
            f -= a
        assert not f
    check = list(z)
    for e,path in enumerate(C.inc):
        assert abs(val[e])<=free[e]
        for j,s in path:
            check[j] -= s*val[e]
    assert all(abs(y)<=b for y,b in zip(check,bound))
    return Decision(val,None,k,len(pairs),forced)
