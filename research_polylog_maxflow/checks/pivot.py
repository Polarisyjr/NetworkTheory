"""Split a residual maximum flow at a vertex after optimizing its bypass."""
from collections import Counter
from blocking import block
from deficit import div
from port_repair import subtransport
from scale_merge import advance, reachable, feasible
from tight_tree import verify_transport


def residual(n,g,x):
    """Keep original indices and signed changes. Terminals are 0,n-1."""
    arcs,refs = [],[]
    for i,((u,v,c),z) in enumerate(zip(g,x)):
        if z<c and u!=n-1 and v and u!=v:
            arcs.append((u,v,c-z))
            refs.append((i,1))
        if z and v!=n-1 and u and u!=v:
            arcs.append((v,u,z))
            refs.append((i,-1))
    return arcs,refs


def project(g,refs,x,y):
    for (i,sign),z in zip(refs,y):
        x[i] += sign*z
    assert all(0<=w<=c for (_,_,c),w in zip(g,x))


def region(n,g,s,t):
    """Keep just arcs on directed walks from s to t. Drop terminal detours."""
    adj = [[] for _ in range(n)]
    rev = [[] for _ in range(n)]
    for u,v,c in g:
        if c and u!=v and u!=t and v!=s:
            adj[u].append(v)
            rev[v].append(u)
    a,b = reachable(n,adj,s),reachable(n,rev,t)
    return [i for i,(u,v,c) in enumerate(g)
            if c and u!=v and u!=t and v!=s and a[u]<n and b[v]<n]


def independent(n,g):
    """Parallel blocks after deleting both terminals. No direct terminal arc."""
    adj = [[] for _ in range(n)]
    for u,v,c in g:
        if u and v!=n-1:
            adj[u].append(v)
            adj[v].append(u)
    which = [-1]*n
    groups = []
    for v in range(1,n-1):
        if which[v]!=-1:
            continue
        queue = [v]
        which[v] = len(groups)
        groups.append([])
        for u in queue:
            for w in adj[u]:
                if which[w]==-1:
                    which[w] = which[v]
                    queue.append(w)
    for i,(u,v,c) in enumerate(g):
        groups[which[u or v]].append(i)
    return groups


def truncate(n,g,y,F,limit):
    if F==limit:
        return y
    if not limit:
        return [0]*len(y)
    ids = [i for i,z in enumerate(y) if z]
    value,f = block(n,[(g[i][0],g[i][1],y[i]) for i in ids],0,n-1,limit)
    assert value==limit
    z = [0]*len(g)
    for i,w in zip(ids,f):
        z[i] = w
    return z


def rank(n,g):
    inc,out = [0]*n,[0]*n
    for u,v,c in g:
        inc[v] += c
        out[u] += c
    return sorted(range(1,n-1),key=lambda v:-min(inc[v],out[v]))


def support(g):
    return len({(min(u,v),max(u,v)) for u,v,c in g if c and u!=v})


def balance(n,g,x,U,stats,correction):
    """Correct the imbalance left by a contracted set. The old terminals
    may be used internally by the correction, even in an optimal solution.
    """
    b = div(n,g,x)
    assert b[0]==U and b[-1]==-U
    b[0] = b[-1] = 0
    D = sum(max(w,0) for w in b)
    if not D:
        return U,x
    assert D<=U
    stats['imbalance'] += D
    arcs,refs = [],[]
    for i,((u,v,c),z) in enumerate(zip(g,x)):
        if c>z:
            arcs.append((u+1,v+1,c-z))
            refs.append((i,1))
        if z:
            arcs.append((v+1,u+1,z))
            refs.append((i,-1))
    supply,demand = [0]*n,[0]*n
    if b.count(-D)==b.count(D)==1:
        # Without the auxiliary terminals, parallel paths can separate.
        ids = list(range(len(arcs)))
        size,edges = compact(arcs,ids,b.index(-D)+1,b.index(D)+1)
        J,z = correction(size,edges)
        if J>D:
            z = truncate(size,edges,z,J,D)
            J = D
    else:
        for i,w in enumerate(b):
            if w<0:
                arcs.append((0,i+1,-w))
            if w>0:
                arcs.append((i+1,n+1,w))
        J,z = correction(n+2,arcs)
    assert J<=D
    stats['correction'] += J
    project(g,refs,x,z[:len(refs)])
    if J==D:
        return U,x
    for i,w in enumerate(div(n,g,x)):
        supply[i] = max(0,w)
        demand[i] = max(0,-w)
    assert sum(supply)==sum(demand)==U+D-J
    a,h = [0]*n,[0]*n
    a[0] = h[-1] = U
    y,src,dst = subtransport(n,g,x,supply,demand,a,h)
    assert src[0]==dst[-1]==U-D+J
    return U-D+J,y


def second_layer(n,g):
    """Choose the busier of the two second BFS layers, far from the other end."""
    adj,rev = [[] for _ in range(n)],[[] for _ in range(n)]
    for u,v,c in g:
        adj[u].append(v)
        rev[v].append(u)
    ds = reachable(n,adj,0)
    if ds[n-1]<5:
        return []
    dt = reachable(n,rev,n-1)
    forward = sum(ds[u]==1 and ds[v]==2 for u,v,c in g)
    backward = sum(dt[u]==2 and dt[v]==1 for u,v,c in g)
    d = ds if forward>=backward else dt
    return [v for v in range(1,n-1) if d[v]==2]


def route(n,g,*,probe=2,trials=2,depth=None,stats=None,pick=rank,batches=(),reuse=True,power=4,
          shell=False):
    """Solve from 0 to n-1. Keep failed bypass attempts as feasible flows."""
    assert n>=2 and probe>=0 and trials>=0 and type(power) is int and power>=0
    assert all(0<=u<n and 0<=v<n and type(c) is int and c>=0 for u,v,c in g)
    assert all(type(w) is int and w>=2 for w in batches)
    if stats is None:
        stats = Counter()
    if depth is None:
        depth = 2*(n+len(g)).bit_length()
    for key in ('calls','volume','peak_level','splits','parallel','bypass','tried',
                'imbalance','correction','correction_work','correction_phases',
                'shells','early','reused','overlap','batches','rejected','demand','tail','weighted','scan','phases','active'):
        stats.setdefault(key,0)

    def cost(g):
        k = support(g)
        return k*k.bit_length()**power

    def charge(n,g):
        # Evaluate after the same trimming and parallel decomposition as rec.
        ids = region(n,g,0,n-1)
        ids = [i for i in ids if g[i][:2]!=(0,n-1)]
        size,edges = compact(g,ids,0,n-1)
        return sum(cost([edges[i] for i in group]) for group in independent(size,edges))

    def rec(n,g,level):
        stats['calls'] += 1
        stats['volume'] += len(g)+n
        stats['peak_level'] = max(stats['peak_level'],level)
        # Aggregate in each direction separately. Opposing directions
        # can persist, but each unordered pair projects to at most one child.
        buckets = {}
        total = 0
        x = [0]*len(g)
        for i,(u,v,c) in enumerate(g):
            if u==0 and v==n-1:
                x[i] = c
                total += c
            elif u!=n-1 and v and u!=v and c:
                buckets.setdefault((u,v),[]).append(i)
        arcs = [(u,v,sum(g[i][2] for i in ids)) for (u,v),ids in buckets.items()]
        ids = region(n,arcs,0,n-1)
        if ids:
            N,H = compact(arcs,ids,0,n-1)
            parts = independent(N,H)
            stats['parallel'] += len(parts)-1
            for group in parts:
                size,edges = compact(H,group,0,N-1)
                F,y = piece(size,edges,level)
                assert feasible(size,edges,y,F)
                total += F
                for p,z in zip(group,y):
                    for j in buckets[arcs[ids[p]][:2]]:
                        x[j] = min(g[j][2],z)
                        z -= x[j]
                    assert not z
        assert feasible(n,g,x,total)
        return total,x

    def piece(n,g,level):
        x = [0]*len(g)
        F = 0
        bound = min(sum(c for u,v,c in g if u==0),sum(c for u,v,c in g if v==n-1))
        if level<depth and (trials or batches or shell) and bound>1:
            order = pick(n,g)
            sizes = [(v,) for v in order[:trials]]
            sizes.extend(order[:w] for w in batches if w<=len(order))
            layer = second_layer(n,g) if shell else []
            if layer:
                sizes.append(layer)
            for group in sizes:
                ports = set(group)
                assert all(0<v<n-1 for v in ports)
                ids = [i for i,(a,b,c) in enumerate(g) if a not in ports and b not in ports]
                y = [0]*len(ids)
                log = []
                B,cut = advance(n,[g[i] for i in ids],y,0,log,probe,stats)
                stats['tried'] += 1
                if B>F or cut is not None:
                    z = [0]*len(g)
                    for i,w in zip(ids,y):
                        z[i] = w
                    if cut is not None:
                        stats['shells'] += int(group is layer)
                        stats['splits'] += 1
                        stats['bypass'] += B
                        v = group[0]
                        if len(ports)==1:
                            return split(n,g,v,z,B,level)
                        stats['batches'] += 1
                        h = [(v if a in ports else a,v if b in ports else b,c)
                             for a,b,c in g]
                        costs = []
                        U,z = split(n,h,v,z,B,level,costs)
                        budget = cost(g)
                        assert sum(costs)<=budget
                        free = budget+budget//max(1,depth)-sum(costs)
                        def correct(size,arcs):
                            ids = region(size,arcs,0,size-1)
                            if not ids:
                                return 0,[0]*len(arcs)
                            N,H = compact(arcs,ids,0,size-1)
                            f,log = [0]*len(H),[]
                            J,cut = 0,None
                            if shell:
                                J,cut = advance(N,H,f,0,log,1,stats)
                            if cut is not None:
                                stats['early'] += 1
                            elif reuse and charge(N,H)<=free:
                                stats['reused'] += 1
                                J,f = rec(N,H,level+1)
                            else:
                                stats['overlap'] += int(reuse)
                                J,cut = advance(N,H,f,J,log,None,stats)
                                assert cut is not None
                                stats['correction_work'] += (N+len(H))*len(log)
                                stats['correction_phases'] += len(log)
                            y = [0]*len(arcs)
                            for p,w in zip(ids,f):
                                y[p] = w
                            return J,y
                        return balance(n,g,z,U,stats,correct)
                    F,x = B,z
                stats['rejected'] += 1
        log = []
        F,cut = advance(n,g,x,F,log,None,stats)
        assert cut is not None
        stats['tail'] += len(log)
        stats['weighted'] += (n+len(g))*len(log)
        return F,x

    def split(n,g,v,x,F,level,costs=None):
        arcs,refs = residual(n,g,x)
        sides = []
        for a,b in ((0,v),(v,n-1)):
            ids = region(n,arcs,a,b)
            N,H = compact(arcs,ids,a,b)
            sides.append((ids,N,H))
        assert not set(sides[0][0]).intersection(sides[1][0])
        if any(not ids for ids,N,H in sides):
            return F,x
        if costs is not None:
            costs.extend(charge(N,H) for ids,N,H in sides)
        answers = [rec(N,H,level+1) for ids,N,H in sides]
        delta = min(A for A,y in answers)
        stats['demand'] += delta
        for (ids,N,H),(A,y) in zip(sides,answers):
            f = truncate(N,H,y,A,delta)
            project(g,[refs[i] for i in ids],x,f)
        return F+delta,x

    return rec(n,g,0)


def compact(g,ids,s,t):
    labels = {s:0}
    for i in ids:
        for u in g[i][:2]:
            if u!=t:
                labels.setdefault(u,len(labels))
    labels[t] = len(labels)
    return len(labels),[(labels[g[i][0]],labels[g[i][1]],g[i][2]) for i in ids]


def solve(n,g,s,t,**options):
    assert 0<=s<n and 0<=t<n and s!=t
    order = [s]+[v for v in range(n) if v!=s and v!=t]+[t]
    ids = {v:i for i,v in enumerate(order)}
    F,x = route(n,[(ids[u],ids[v],c) for u,v,c in g],**options)
    cert = [0]*(2*len(g))+[F]
    cert[::2] = x+[F]
    answer = verify_transport(n,g,s,t,cert)
    assert answer is not None
    return answer
