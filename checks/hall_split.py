"""Split columns of a capacitated transport, then reuse both partial optima."""
from collections import deque
from blocking import block
from scale_merge import advance
from port_repair import subtransport
from tight_tree import verify_transport


def hall(a,b,g,S):
    """Column capacity minus mandatory allocation of a full row vector."""
    outside = [0]*len(a)
    for i,j,c in g:
        if j not in S:
            outside[i] += c
    return sum(b[j] for j in S)-sum(max(0,w-z) for w,z in zip(a,outside))


def profile(a,b,g,order):
    """All prefix slacks including the empty prefix."""
    remain = [0]*len(a)
    cols = [[] for _ in b]
    for i,j,c in g:
        remain[i] += c
        cols[j].append((i,c))
    assert all(u>=v for u,v in zip(remain,a))
    H = [0]
    for j in order:
        h = H[-1]+b[j]
        for i,c in cols[j]:
            h += max(0,a[i]-remain[i])
            remain[i] -= c
            h -= max(0,a[i]-remain[i])
        H.append(h)
    return H


def network(a,b,g,x):
    """Embed a partial allocation in the usual row-column flow graph."""
    r = len(a)
    n = r+len(b)+2
    h = [(1+i,1+r+j,c) for i,j,c in g]
    rows,cols = [0]*r,[0]*len(b)
    for (i,j,_),z in zip(g,x):
        rows[i] += z
        cols[j] += z
    h.extend((0,i+1,c) for i,c in enumerate(a))
    h.extend((r+1+j,n-1,c) for j,c in enumerate(b))
    return n,h,x+rows+cols


def levels(a,b,g,x):
    """Even/odd BFS from unused rows. No paths through a terminal."""
    r = len(a)
    rem = list(a)
    adj = [[] for _ in range(r+len(b))]
    for (i,j,c),z in zip(g,x):
        rem[i] -= z
        if z<c:
            adj[i].append(r+j)
        if z:
            adj[r+j].append(i)
    inf = len(adj)+1
    d = [inf]*len(adj)
    Q = deque(i for i,u in enumerate(rem) if u)
    for i in Q:
        d[i] = 0
    while Q:
        u = Q.popleft()
        for v in adj[u]:
            if d[v]==inf:
                d[v] = d[u]+1
                Q.append(v)
    return d[r:]


def partition(a,b,g,order,k,used=None):
    left = set(order[:k])
    ar = [0]*len(a)
    for i,j,c in g:
        if j not in left:
            ar[i] = min(a[i],ar[i]+c)
    al = [x-y for x,y in zip(a,ar)]
    if used is not None:
        cap = [0]*len(a)
        for i,j,c in g:
            if j in left:
                cap[i] += c
        al = [min(x-y,c) for x,y,c in zip(a,used,cap)]
    children = []
    for quota,cols in ((al,order[:k]),(ar,order[k:])):
        rows = {i:j for j,i in enumerate(i for i,z in enumerate(quota) if z)}
        col_id = {v:i for i,v in enumerate(cols)}
        ids = [p for p,(i,j,c) in enumerate(g) if i in rows and j in col_id]
        e = [(rows[g[p][0]],col_id[g[p][1]],g[p][2]) for p in ids]
        children.append(([quota[i] for i in rows],[b[j] for j in cols],e,ids))
    return children


def protect(a,b,g,x):
    """Preserve optimal column totals while covering a feasible row baseline."""
    r = len(a)
    s = r+len(b)
    t = s+1
    avail = b[:]
    target = [0]*r
    cur = [0]*r
    arcs = []
    changes = []
    for p,((i,j,c),z) in enumerate(zip(g,x)):
        y = min(c,a[i]-target[i],avail[j])
        target[i] += y
        avail[j] -= y
        cur[i] += z
        if y!=z:
            forward = y>z
            arcs.append((i,r+j,y-z) if forward else (r+j,i,z-y))
            changes.append((p,1 if forward else -1))
    want = 0
    for i,(u,v) in enumerate(zip(target,cur)):
        if u>v:
            arcs.append((s,i,u-v))
            want += u-v
        elif u<v:
            arcs.append((i,t,v-u))
    if want:
        value,f = block(t+1,arcs,s,t,want)
        assert value==want
        for (p,sign),w in zip(changes,f):
            x[p] += sign*w
    return want


def unrestricted(a,b,g,x):
    """Block long paths without entering an unused row or leaving a free column."""
    n,h,y = network(a,b,g,x)
    residual = []
    refs = []
    rows = y[len(g):len(g)+len(a)]
    cols = y[len(g)+len(a):]
    for p,((u,v,c),w) in enumerate(zip(h,y)):
        if c>w:
            residual.append((u,v,c-w))
            refs.append((p,1))
        if w and p<len(g):
            i,j,_ = g[p]
            if rows[i]<a[i] or cols[j]<b[j]:
                continue
            residual.append((v,u,w))
            refs.append((p,-1))
    value,f = block(n,residual,0,n-1,1+sum(a))
    for (p,sign),z in zip(refs,f):
        y[p] += sign*z
    assert sum(y[:len(g)])==sum(x)+value
    return value,y[:len(g)]


def assign(a,b,g,*,probe=2,adaptive=True,refund=True,anchor=True,
           broad=True,order=None,stats=None,trace=None,junction=None,prior=False):
    """Maximize assignment subject to upper bounds on both sides and edges."""
    if stats is None:
        stats = {}
    assert probe is None or probe>=0
    stats.update(scan=0,phases=0,active=0,joins=0,depth=0,volume=0,peak=0,
                 repairs=0,max_gap=0,paid=0,skips=0,moved=0,broad_gain=0,gain=0,unfilled=0,leaves=[])
    stats['prior_hits'] = 0
    if junction is not None:
        from pivot import residual,route,project
        stats.update(pivot={},pivot_gain=0)
    if order is None:
        order = list(range(len(b)))
    assert sorted(order)==list(range(len(b)))
    assert all(isinstance(z,int) and z>=0 for z in a+b)
    assert all(0<=i<len(a) and 0<=j<len(b) and isinstance(c,int) and c>=0
               for i,j,c in g)

    def rec(a,b,g,order,depth,labels):
        mass = len(a)+len(b)+len(g)
        stats['volume'] += mass
        stats['depth'] = max(stats['depth'],depth)
        prefix = [0]*len(g)
        total = sum(a)
        def finish(F,x):
            stats['unfilled'] += sum(b)-F
            stats['leaves'].append(([labels[i] for i in order],sum(b)-F))
            return F,x
        if not total or not sum(b):
            return finish(0,prefix)
        def improve(x,stop):
            n,net,y = network(a,b,g,x)
            log = []
            F,cut = advance(n,net,y,sum(x),log,stop,stats)
            return F,y[:len(g)],cut,log

        F,x,cut,first = improve(prefix,None if len(b)<=1 else probe)
        if cut is not None:
            return finish(F,x)
        if adaptive:
            d = levels(a,b,g,x)
            order = sorted(order,key=d.__getitem__)
        H = profile(a,b,g,order)
        m = len(b)
        r = (m+2)//3
        k = min(range(r,m-r+1),key=lambda j:(H[j],abs(m-2*j)))
        h = H[k]
        left,right = partition(a,b,g,order,k)
        warm = [0]*len(g)
        def place(child):
            a1,b1,g1,index = child
            cols = order[k:] if child is right else order[:k]
            names = [labels[i] for i in cols]
            candidate = None
            if prior and child is right:
                # Try the input-order greedy allocation, then one broad phase.
                # Saturation of either side is an optimality certificate.
                u,v = a1[:],b1[:]
                trial = []
                for i,j,c in g1:
                    w = min(c,u[i],v[j])
                    trial.append(w)
                    u[i] -= w
                    v[j] -= w
                _,trial = unrestricted(a1,b1,g1,trial)
                if sum(trial)==min(sum(a1),sum(b1)):
                    candidate = trial
            if candidate is None:
                y,z = rec(a1,b1,g1,list(range(len(b1))),depth+1,names)
            else:
                y,z = sum(candidate),candidate
                stats['prior_hits'] += 1
                stats['unfilled'] += sum(b1)-y
                stats['leaves'].append((names,sum(b1)-y))
            if child is right and refund and anchor:
                stats["moved"] += protect(a1,b1,g1,z)
            for i,w in zip(index,z):
                warm[i] = w
            return sum(a1)-y,z

        dr,_ = place(right)
        if refund:
            used = [0]*len(a)
            for (i,j,c),z in zip(g,warm):
                used[i] += z
            left,_ = partition(a,b,g,order,k,used)
        dl,z = place(left)
        start = sum(warm)
        if refund:
            # A left min cut lifts to a lower bound on the parent deficit.
            da,db,dg,_ = left
            d = levels(da,db,dg,z)
            S = {order[j] for j,w in enumerate(d) if w<len(da)+len(db)+1}
            bound = -hall(a,b,g,S)
        else:
            assert start==total-dl-dr
            bound = dl
        upper = total-max(0,bound,dr-h)
        assert max(start,F)<=upper<=min(total,sum(b))
        assert upper-start<=min(dr,sum(left[1])-sum(z))
        if start>F:
            F,x = start,warm
        if broad and F<upper:
            delta,x = unrestricted(a,b,g,x)
            F += delta
            stats['broad_gain'] += delta
        gap = upper-F
        if gap and junction is not None:
            n,net,y = network(a,b,g,x)
            arcs,refs = residual(n,net,y)
            delta,f = route(n,arcs,stats=stats['pivot'],**junction)
            project(net,refs,y,f)
            x = y[:len(g)]
            assert sum(x)==F+delta<=upper
            stats['pivot_gain'] += delta
            result,log = F+delta,[]
        elif gap:
            result,x,cut,log = improve(x,None)
            assert cut is not None and result<=upper
        else:
            result,log = F,[]
            stats['skips'] += 1
        assert len(log)<=result-F<=gap<=dr
        stats['gain'] += result-start
        stats['joins'] += 1
        stats['repairs'] += len(log)
        stats['peak'] = max(stats['peak'],len(log))
        stats['max_gap'] = max(stats['max_gap'],gap)
        stats['paid'] += mass*len(log)
        if trace:
            trace(depth,m,k,h,bound,dr,start,F,upper,result,len(log))
        return result,x

    available = [0]*len(a)
    for i,j,c in g:
        available[i] += c
    a = [min(z,c) for z,c in zip(a,available)]
    F,x = rec(a,b,g,order,0,list(range(len(b))))
    stats['leaves'].reverse()
    assert stats['repairs']+stats['broad_gain']<=stats['gain']==stats['unfilled']-(sum(b)-F)
    if junction is not None:
        assert stats['pivot_gain']+stats['broad_gain']<=stats['gain']
    return F,x


def source_order(n,g,s,t):
    adj = [[] for _ in range(n)]
    for u,v,c in g:
        if c and v!=t:
            adj[u].append(v)
    order = [s]
    seen = {s,t}
    for u in order:
        for v in adj[u]:
            if v not in seen:
                order.append(v)
                seen.add(v)
    return order+[v for v in range(n) if v not in seen]+[t]


def defects(n,g,s,t,order):
    """Upper bounds on unfilled columns, with s always available as a row."""
    assert sorted(order)==list(range(n))
    inc,out = [0]*n,[0]*n
    arcs = [dict() for _ in range(n)]
    for u,v,c in g:
        if u==v or v==s or u==t:
            continue
        inc[v] += c
        out[u] += c
        arcs[v][u] = arcs[v].get(u,0)+c
    B = min(inc[t],out[s])
    h = [min(a,b) for a,b in zip(inc,out)]
    h[s] = B
    loss = [0]*n
    later = [0]*n
    seen = set()
    for v in reversed(order):
        if v==s:
            continue
        full = safe = 0
        for u,c in arcs[v].items():
            if u not in seen:
                full += min(h[u],c)
                safe += c if u==s else min(max(0,h[u]-later[u]),c)
                later[u] += c
        demand = B if v==t else min(B,h[v],later[v]) if t in seen else 0
        loss[v] = max(0,min(B-full,demand-safe))
        seen.add(v)
    return loss


def solve(n,edges,s,t,**options):
    """One transportation optimum suffices for a flow and a matching cut."""
    assert 0<=s<n and 0<=t<n and s!=t
    assert all(isinstance(c,int) and c>=0 for u,v,c in edges)
    ids = [i for i,(u,v,c) in enumerate(edges) if c and u!=v and u!=t and v!=s]
    g = [edges[i] for i in ids]
    out,inc = [0]*n,[0]*n
    for u,v,c in g:
        out[u] += c
        inc[v] += c
    h = [min(p,q) for p,q in zip(out,inc)]
    B = min(out[s],inc[t])
    a,b = h[:],h[:]
    a[s] = b[t] = B
    diag = [(i,i,z) for i,z in enumerate(h) if z]
    entries = diag+g
    value,f = assign(a,b,entries,**options)
    F = value-sum(h)
    stats = options.get('stats')
    if stats is not None and options.get('refund',True) and options.get('anchor',True):
        order = [v for cols,_ in stats['leaves'] for v in cols]
        loss = defects(n,edges,s,t,order)
        assert all(d<=sum(loss[v] for v in cols) for cols,d in stats['leaves'])
        stats['defect'] = sum(loss)
    assert 0<=F<=B
    rows,cols = a[:],b[:]
    for (i,j,c),z in zip(entries,f):
        rows[i] -= z
        cols[j] -= z
    assert sum(rows)==sum(cols)==B-F
    takes,gives = [0]*n,[0]*n
    takes[s] = gives[t] = B
    cols[s] += B
    rows[t] += B
    selected,src,dst = subtransport(n,g,f[len(diag):],cols,rows,takes,gives)
    assert src[s]==dst[t]==F
    result = [0]*(2*len(edges))+[F]
    for i,z in zip(ids,selected):
        result[2*i] = z
    answer = verify_transport(n,edges,s,t,result)
    assert answer is not None
    return answer
