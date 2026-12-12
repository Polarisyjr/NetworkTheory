"""Quantized costs and minimum imbalance on a sparse tight graph.
The diagnostic implementation uses Python integers, sets and a heap.
"""
from collections import deque
from heapq import heappop, heappush
from deficit import div, mass
from multi_price import multi_step


def minimum_defect(d, edges, child):
    """Return a box point minimizing |d-Dx|_1. No endpoint sign promises.
    child(n,g) solves one integer s=0,t=n-1 maximum flow.
    """
    n = len(d)
    assert sum(d)==0
    row = list(edges)
    x = [0]*len(row)
    adj = [set() for _ in d]
    for i,(u,v,w) in enumerate(row):
        assert w>=0
        if u!=v and w:
            adj[u].add(i)
            adj[v].add(i)
    rem = list(d)
    todo = deque(v for v in range(n) if len(adj[v])<=2)
    stack = []

    def take(v,into):
        i = adj[v].pop()
        a,b,w = row[i]
        u = a+b-v
        adj[u].remove(i)
        sign = 1 if (b==v)==into else -1
        return i,u,sign,min(0,w*sign),max(0,w*sign)

    while todo:
        v = todo.popleft()
        if not adj[v]:
            continue
        assert len(adj[v])<=2
        i,a,s,l,h = take(v,True)
        if not adj[v]:
            left = min(h,max(l,-rem[v]))
            x[i] = s*left
            rem[a] -= left
            if len(adj[a])<=2:
                todo.append(a)
            continue
        j,b,t,r,k = take(v,False)
        lo,hi = max(l+rem[v],r),min(h+rem[v],k)
        if lo<=hi:
            left,right = lo-rem[v],lo
        elif h+rem[v]<r:
            left,right = h,r
        else:
            left,right = l,k
        x[i],x[j] = s*left,t*right
        rem[a] -= left
        rem[b] += right
        if lo<hi and a!=b:
            p = len(row)
            row.append((a,b,hi-lo))
            adj[a].add(p)
            adj[b].add(p)
            x.append(0)
            stack.append((p,i,s,j,t))
        for u in (a,b):
            if len(adj[u])<=2:
                todo.append(u)

    # Remaining supplies need not sum to zero. Routing the largest
    # amount from positive to negative sites minimizes the 1-norm.
    live = {v for v in range(n) if adj[v]}
    indices = [i for i,(u,v,_) in enumerate(row) if i in adj[u]]
    num = {v:i for i,v in enumerate(sorted(live),1)}
    sink = len(num)+1
    g = [(num[row[i][0]],num[row[i][1]],row[i][2]) for i in indices]
    g.extend((0,num[v],rem[v]) if rem[v]>0 else (num[v],sink,-rem[v])
             for v in sorted(live) if rem[v])
    if any(rem[v]>0 for v in live) and any(rem[v]<0 for v in live):
        _,sol,_ = child(sink+1,g)
        for i,w in zip(indices,sol):
            x[i]=w
    for p,i,s,j,t in reversed(stack):
        x[i]+=s*x[p]
        x[j]+=t*x[p]
    assert all(0<=z<=w for z,(_,_,w) in zip(x,row))
    return x[:len(edges)],len(g)


def tree_shift(b,dist,order,parent,boundary,sweep=None):
    """Best prices for independent rooted trees with pooled sinks.
    Truncate the most expensive entries first. Python uses small-to-large
    heap insertion. An unsuccessful proposal does not change the state.
    """
    heaps = [[] for _ in b]
    amount = [0]*len(b)
    limit = [None]*len(b)
    for cost,cap,u in boundary:
        heappush(heaps[u],(-cost,cap))
        amount[u]+=cap
    for u in reversed(order):
        par = parent[u]
        if not par and sweep is not None:
            limit[u] = sweep[0]
            continue
        cap = par[1] if par else b[u]
        if not par and amount[u]<cap:
            return None
        if amount[u]>=cap:
            while amount[u]>cap:
                neg,w = heappop(heaps[u])
                left = min(amount[u]-cap,w)
                amount[u]-=left
                if w>left:
                    heappush(heaps[u],(neg,w-left))
            limit[u] = -heaps[u][0][0]
        if par:
            v = par[0]
            amount[v]+=amount[u]
            if len(heaps[u])>len(heaps[v]):
                heaps[u],heaps[v] = heaps[v],heaps[u]
            for item in heaps[u]:
                heappush(heaps[v],item)
            heaps[u] = []
    result = [0]*len(b)
    for u in order:
        if parent[u]:
            p = limit[parent[u][0]]
            limit[u] = p if limit[u] is None else min(p,limit[u])
        result[u] = max(0,limit[u]-dist[u])
    if sweep is not None:
        return best_shift(dist,result,b,parent,*sweep)
    return result


def close_caps(cap,b,end,adj):
    """Extend heights through arcs that can carry the whole deficit.
    Heights of negative sites are fixed at zero.
    """
    D = mass(b)
    rev = [[] for _ in b]
    for u,row in enumerate(adj):
        for v,w,c in row:
            if c>=D:
                rev[v].append((u,w,c))

    def extend(graph,start):
        best = list(start)
        queue = []
        for u,h in enumerate(best):
            heappush(queue,(-h,u))
        while queue:
            neg,u = heappop(queue)
            if -neg!=best[u]:
                continue
            for v,w,c in graph[u]:
                if c>=D and -neg-w>best[v]:
                    best[v] = -neg-w
                    heappush(queue,(-best[v],v))
        return best

    bound = extend(rev,[end if z<0 else 0 for z in b])
    seed = [min(k,end-a) for k,a in zip(cap,bound)]
    return extend(adj,seed)


def compatible(dist,cap,b,parent,end,adj,threshold):
    # Clock at v is dist[v]+height[v]. Enforce heavy residual and
    # reverse parent constraints with nonnegative reduced lengths.
    D = mass(b)
    graph = [[] for _ in b]
    seed = [0]*len(b)
    for u,row in enumerate(adj):
        if dist[u] is None:
            continue
        seed[u] = min(end,dist[u]+cap[u])
        if parent[u]:
            graph[u].append((parent[u][0],0,D))
        for v,w,c in row:
            if c>=threshold:
                z = w+dist[u]-(dist[v] if b[v]>=0 else 0)
                assert z>=0
                graph[u].append((v,z,D))
    bound = close_caps(seed,b,end,graph)
    return [0 if d is None else max(0,h-d) for h,d in zip(bound,dist)]


def best_shift(dist,cap,b,parent,end,adj,hard):
    if hard=='series':
        direct = best_shift(dist,cap,b,parent,end,adj,'pooled')
        folded = series_shift(b,end,adj)
        def value(z):
            return sum(r*h for r,h in zip(b,z))-sum(
                c*max(0,z[u]-z[v]-w) for u,row in enumerate(adj) for v,w,c in row)
        return folded if folded is not None and value(folded)>value(direct) else direct
    if hard in ('scales','pooled'):
        options = [False]+[1<<i for i in range(mass(b).bit_length())]
        if hard=='pooled':
            options.extend(-t for t in options[1:])
        def score(z):
            return sum(r*h for r,h in zip(b,z))-sum(
                c*max(0,z[u]-z[v]-w) for u,row in enumerate(adj) for v,w,c in row)
        return max((best_shift(dist,cap,b,parent,end,adj,t) for t in options),key=score)
    if hard:
        if hard is not True:
            threshold = mass(b) if hard=='clock' else hard
            if threshold<0:
                threshold = -threshold
                pooled = [[] for _ in b]
                for u,row in enumerate(adj):
                    prev,total = None,0
                    for v,w,c in sorted(row):
                        if prev!=v:
                            prev,total = v,0
                        if total<threshold<=total+c:
                            pooled[u].append((v,w,threshold))
                        total+=c
                graph = pooled
            else:
                graph = adj
            cap = compatible(dist,cap,b,parent,end,graph,threshold)
        else:
            cap = close_caps(cap,b,end,adj)
        for v in range(len(b)):
            if cap[v]:
                assert dist[v] is not None
                cap[v] = min(cap[v],max(0,end-dist[v]))
        D = mass(b) if hard is True else threshold
        assert all(cap[u]-cap[v]<=w for u,row in enumerate(adj)
                   for v,w,c in row if c>=D)
    # Sweep the exact dual gain, including all arcs omitted from the tree.
    events = {0:0,end:0}
    def add(l,r,s):
        if l<r and s:
            events[l] = events.get(l,0)+s
            events[r] = events.get(r,0)-s
    def at(v,t):
        return min(cap[v],max(0,t-dist[v])) if cap[v] else 0
    for u,row in enumerate(adj):
        if not cap[u]:
            continue
        add(dist[u],dist[u]+cap[u],b[u])
        for v,w,c in row:
            points = [0,end,dist[u],dist[u]+cap[u]]
            if cap[v]:
                points.extend((dist[v],dist[v]+cap[v]))
            points.sort()
            for l,r in zip(points,points[1:]):
                a = at(u,l)-at(v,l)-w
                z = at(u,r)-at(v,r)-w
                # The affine part has slope 0 or +/-1.
                if a<z:
                    add(l+max(0,-a),r,-c)
                elif a>z:
                    add(l,r-max(0,-z),c)
    slope = value = best = last = arg = 0
    for t in sorted(events):
        value += slope*(t-last)
        if value>best:
            best,arg = value,t
        slope += events[t]
        last = t
    result = [at(v,arg) for v in range(len(b))]
    assert best==sum(z*t for z,t in zip(b,result))-sum(
        c*max(0,result[u]-result[v]-w)
        for u,row in enumerate(adj) for v,w,c in row)
    return result


def jump(n,edges,x,b,price):
    """b = -Dx. Send residual paths from positive b to negative b."""
    adj = [[] for _ in b]
    for (u,v,w),f,c in zip(edges,x,price):
        if f<w:
            assert c>=0
            adj[u].append((v,c,w-f))
        if f:
            assert c<=0
            adj[v].append((u,-c,f))
    dist = [None]*n
    queue = []
    for u,z in enumerate(b):
        if z>0:
            dist[u] = 0
            heappush(queue,(0,u))
    parent = [None]*n
    order,boundary = [],[]
    while queue:
        delta,u = heappop(queue)
        if dist[u]!=delta:
            continue
        order.append(u)
        for v,w,cap in adj[u]:
            if b[v]<0:
                continue
            a = delta+w
            if dist[v] is None or dist[v]>a:
                parent[v] = u,cap
                dist[v] = a
                heappush(queue,(a,v))
    for (u,v,w),f,c in zip(edges,x,price):
        if f<w and dist[u] is not None and b[v]<0:
            boundary.append((dist[u]+c,w-f,u))
        if f and dist[v] is not None and b[u]<0:
            boundary.append((dist[v]-c,f,v))
    boundary.sort()
    assert boundary and boundary[0][0]>0
    D = mass(b)
    def shift(t):
        return [0 if a is None else max(0,t-a) for a in dist]
    total = 0
    for delta,w,_ in boundary:
        total += w
        if total>=D:
            gain = D*delta-sum(c*max(0,delta-a) for a,c,_ in boundary)
            return ((shift(boundary[0][0]),boundary[0][0]),(shift(delta),delta,gain),
                    lambda end,hard: tree_shift(b,dist,order,parent,boundary,(end,adj,hard) if end else None))
    raise AssertionError('zero circulation always feasible')


def repair(n,edges,cost,L,y,T,child,*,batch=False,tree=False,sweep=False,hard=False,limit=None,audit=None,radius=False,multi=0,sp=False):
    """Returns optimal circulation for rounded reduced costs and a phase trace.
    The last arc is the return arc. y and T represent initial potential y/T.
    """
    assert len(edges)==len(cost) and T>0 and L>0
    z = [c*T-y[u]+y[v] for c,(u,v,_) in zip(cost,edges)]
    h = [(1 if a>=0 else -1)*(abs(a)//(L*T)) for a in z]
    p = [0]*n
    log = []
    initial = sum(w*min(0,c) for c,(_,_,w) in zip(h,edges))
    lower = initial
    def closest(p,lower,witness=None):
        price = [c-p[u]+p[v] for c,(u,v,_) in zip(h,edges)]
        assert all(abs(a+T*L*(p[v]-p[u])-T*L*b)<T*L
                   for a,b,(u,v,_) in zip(z,price,edges))
        zero = [i for i,c in enumerate(price) if not c]
        if witness is None:
            x = [w if c<0 else 0 for c,(_,_,w) in zip(price,edges)]
            d = [-a for a in div(n,edges,x)]
            sol,size = minimum_defect(d,[edges[i] for i in zero],child)
            for i,f in zip(zero,sol):
                x[i]=f
        else:
            x,size = witness,0
            assert all(0<=f<=w and c*f==min(c,0)*w
                       for f,c,(_,_,w) in zip(x,price,edges))
        b = [-a for a in div(n,edges,x)]
        deficit = mass(b)
        assert sum(c*f for c,f in zip(price,x))==lower
        return price,x,b,deficit,len(zero),size

    state = closest(p,lower)
    while True:
        price,x,b,deficit,count,size = state
        if audit is not None:
            audit(tuple(p),tuple(x),tuple(b))
        assert not log or deficit<log[-1][0]
        if not deficit:
            log.append((0,0,count,size))
            assert lower==sum(c*f for c,f in zip(h,x))
            assert len(log)*(len(log)-1)//2<=lower-initial
            return x,log
        if limit is not None and len(log)>=limit:
            return None,log
        (step,delta),(wide,t,gain),forest = jump(n,edges,x,b,price)
        if multi or radius:
            plan = multi_step(n,edges,x,b,price,-lower,delta,multi,sp) if multi else None
            if plan is None and radius:
                plan = radius_step(n,edges,x,b,price,-lower,delta)
            if plan:
                proposal,change,count_fixed,*witness = plan
                candidate = [a+z for a,z in zip(p,proposal)]
                trial = closest(candidate,lower+change,*witness)
                if witness:
                    assert trial[3]==deficit-count_fixed
                assert trial[3]<=deficit-count_fixed
                log.append((deficit,max(proposal),count,size))
                lower += change
                p,state = candidate,trial
                continue
        if tree or sweep or hard:
            proposal = forest(-lower if sweep or hard else None,hard)
            if proposal is not None and max(proposal)<=-lower:
                candidate = [a+z for a,z in zip(p,proposal)]
                bound = sum(w*min(0,c-candidate[u]+candidate[v])
                            for c,(u,v,w) in zip(h,edges))
                if sweep or hard:
                    assert bound>=lower+deficit*delta
                if bound>=lower+deficit*delta:
                    trial = closest(candidate,bound)
                    if trial[3]<deficit:
                        log.append((deficit,max(proposal),count,size))
                        lower = bound
                        p,state = candidate,trial
                        continue
        assert gain>=deficit*delta and lower+gain<=0
        if batch and t>delta:
            candidate = [a+z for a,z in zip(p,wide)]
            trial = closest(candidate,lower+gain)
            if trial[3]<deficit:
                log.append((deficit,t,count,size))
                lower += gain
                p,state = candidate,trial
                continue
        lower += deficit*delta
        p = [a+z for a,z in zip(p,step)]
        state = closest(p,lower)
        log.append((deficit,delta,count,size))


def series_shift(b,end,adj):
    """Optimize internal potentials exactly on nonbranching directed paths.
    Propose potentials using the reduced graph. A failed trial is reversible.
    """
    n = len(b)
    inc = [0]*n
    for row in adj:
        for v,w,c in row:
            inc[v]+=1
    inside = [not b[v] and inc[v]==len(adj[v])==1 for v in range(n)]
    paths = []
    g,price = [],[]
    for u,row in enumerate(adj):
        if inside[u]:
            continue
        for v,w,c in row:
            path = [(u,v,w,c)]
            while inside[v]:
                z,a,d = adj[v][0]
                path.append((v,z,a,d))
                v = z
            paths.append(path)
            g.append((u,v,min(e[3] for e in path)))
            price.append(sum(e[2] for e in path))
    if len(g)==sum(map(len,adj)):
        return None
    _,_,forest = jump(n,g,[0]*len(g),b,price)
    result = forest(end,'pooled')
    for path in paths:
        critical = min(range(len(path)),key=lambda j:path[j][3])
        for u,v,w,_ in path[:critical]:
            result[v] = max(0,result[u]-w)
        for u,v,w,_ in reversed(path[critical+1:]):
            result[u] = min(end,result[v]+w)
    assert all(0<=a<=end for a in result)
    assert sum(c*max(0,result[u]-result[v]-w) for u,row in enumerate(adj)
               for v,w,c in row)==sum(c*max(0,result[u]-result[v]-w)
                                      for (u,v,c),w in zip(g,price))
    return result


def radius_step(n,edges,x,b,price,budget,delta):
    """Two imbalance sites. Optimize one bounded shift on components
    with unit entrance or unit exit. Return None if not applicable.
    """
    roots = [v for v,z in enumerate(b) if z>0]
    sinks = [v for v,z in enumerate(b) if z<0]
    if len(roots)!=1 or len(sinks)!=1:
        return None
    root,sink = roots[0],sinks[0]
    d = b[root]
    adj,rev = [[] for _ in b],[[] for _ in b]
    for (u,v,w),f,c in zip(edges,x,price):
        for a,j,cap,length in ((u,v,w-f,c),(v,u,f,-c)):
            if cap and a!=sink and j!=root and a!=j:
                assert length>=0
                adj[a].append((j,length,cap))
                rev[j].append((a,length,cap))

    def distances(start,graph,allowed=None):
        dist = {start:0}
        todo = [(0,start)]
        while todo:
            z,u = heappop(todo)
            if z!=dist[u]:
                continue
            for v,w,_ in graph[u]:
                if allowed is not None and v not in allowed:
                    continue
                a = z+w
                if v not in dist or a<dist[v]:
                    dist[v] = a
                    heappush(todo,(a,v))
        return dist

    dist = distances(root,adj)
    assert dist[sink]==delta
    # Grow the open radius. Once a component has two units on both
    # boundaries, larger radii keep that obstruction.
    par = list(range(n))
    size = [1]*n
    enter,leave = [0]*n,[0]*n
    def find(v):
        while v!=par[v]:
            par[v] = par[par[v]]
            v = par[v]
        return v

    live = set()
    R = budget
    for a,u in sorted((a,v) for v,a in dist.items() if v not in (root,sink)):
        if a>=R:
            break
        live.add(u)
        enter[u] = sum(cap for v,_,cap in rev[u] if v==root)
        leave[u] = sum(cap for v,_,cap in adj[u] if v==sink)
        for v,_,_ in adj[u]+rev[u]:
            if v not in live:
                continue
            i,j = find(u),find(v)
            if i==j:
                continue
            if size[i]<size[j]:
                i,j = j,i
            par[j] = i
            size[i] += size[j]
            enter[i] += enter[j]
            leave[i] += leave[j]
        i = find(u)
        if min(enter[i],leave[i])>1:
            R = a
            break
    if R<=delta:
        return None
    # Reconstruct strict sublevel components, excluding ties at R.
    live = {v for v,a in dist.items() if v not in (root,sink) and a<R}
    back = distances(sink,rev,live)
    gates = [(w,c) for v,w,c in adj[root] if v==sink]
    backwards = set()
    while live:
        component = [live.pop()]
        for u in component:
            for v,_,_ in adj[u]+rev[u]:
                if v in live:
                    live.remove(v)
                    component.append(v)
        entries = [(v,w,c) for v in component for u,w,c in rev[v] if u==root]
        exits = [(u,w,c) for u in component for v,w,c in adj[u] if v==sink]
        if sum(c for u,w,c in exits)<=1:
            gates.extend((dist[u]+w,c) for u,w,c in exits)
        else:
            assert sum(c for v,w,c in entries)==1
            backwards.update(component)
            gates.extend((back[v]+w,c) for v,w,c in entries if v in back)

    t,covered = R,0
    for a,c in sorted(gates):
        covered+=c
        if covered>=d:
            t = min(t,a)
            break
    if t<=delta:
        return None
    shift = [0]*n
    for u,a in dist.items():
        if u!=sink:
            shift[u] = max(0,t-a)
            if u in backwards:
                shift[u] = min(shift[u],back.get(u,t))
    gain = d*t-sum(c*max(0,t-a) for a,c in gates)
    count = min(d,sum(c for a,c in gates if a<=t))
    assert count and gain>=d*delta
    return shift,gain,count
