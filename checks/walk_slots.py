"""Layered blocking with one capacity account per (arc,toll).
Quantities in the blocking routine are in multiples of 1/r.
"""
from collections import deque
from math import inf
from blocking import Node
from deficit import div,round_deficit
from walk_pack import power


def coupled(n, links, s, t, cap, r):
    """links carry tail,head,group. Group -1 denotes an unlimited link."""
    m = len(links)
    out = [[] for _ in range(n)]
    inc = [[] for _ in range(n)]
    copies = [[] for _ in cap]
    left = []
    sentinel = 1+2*r*sum(cap)
    for i,(a,b,g) in enumerate(links):
        out[a].append(i)
        inc[b].append(i)
        if g>=0:
            copies[g].append(i)
        left.append(cap[g] if g>=0 else sentinel)
    assert all(len(row)<=r for row in copies)
    # The finite arcs have a local allowance of cap[g] numerator units.
    full = [0]*len(cap)
    times = [0]*m
    closed = [False]*len(cap)
    ptr = [0]*n
    dead = [False]*n
    selected = [None]*n
    nodes = [Node(i) for i in range(n)]
    links_made = cycles = paths = value = 0

    def detach(v):
        e = selected[v.i]
        left[e] = v.cut()
        selected[v.i] = None

    def drain(v,bound):
        v.access()
        delta = min(bound,v.minimum)
        assert 0<delta<inf
        v.sub(delta)
        empty = []
        # Always cut zeroes closest to the represented root first.
        while v.minimum==0:
            z = v
            while True:
                z.push()
                if z.l and z.l.minimum==0:
                    z = z.l
                elif z.val==0:
                    break
                else:
                    z = z.r
            empty.append(selected[z.i])
            detach(z)
            v.access()
        return delta,empty

    while not dead[s]:
        v = nodes[s].root()
        a = v.i
        if a==t:
            delta,empty = drain(nodes[s],inf)
            paths += 1
            value += delta
        else:
            while ptr[a]<len(out[a]):
                i = out[a][ptr[a]]
                _,b,g = links[i]
                if (g<0 or not closed[g]) and not dead[b]:
                    break
                ptr[a] += 1
            else:
                dead[a] = True
                for e in inc[a]:
                    u = links[e][0]
                    if selected[u]==e:
                        detach(nodes[u])
                continue
            if nodes[b].root() is not v:
                selected[a] = i
                v.link(nodes[b],left[i])
                links_made += 1
                continue
            delta,empty = drain(nodes[b],left[i])
            left[i] -= delta
            if left[i]==0:
                empty.append(i)
            cycles += 1
        # Delay all sibling deletions until every zero on the path is read.
        assert empty
        for e in empty:
            g = links[e][2]
            assert g>=0 and left[e]==0
            times[e] += 1
            full[g] += 1
            left[e] = cap[g]
            if full[g]==r:
                closed[g] = True
                for j in copies[g]:
                    u = links[j][0]
                    if selected[u]==j:
                        detach(nodes[u])

    for a,e in enumerate(selected):
        if e is not None:
            detach(nodes[a])
    used = [(times[i]+1)*cap[g]-left[i] if g>=0 else None
            for i,(_,_,g) in enumerate(links)]
    total = [sum(used[i] for i in row) for row in copies]
    for g,row in enumerate(copies):
        assert full[g] < r+len(row) or not row
        assert total[g]<2*r*cap[g]
        assert not closed[g] or total[g]>=r*cap[g]
    assert cycles+paths<=sum(full)
    return value,closed,total,(cycles,paths,links_made,sum(full))


def slots(n,arcs,s,t,h):
    assert s!=t and h>=1
    r = power(h+1)
    tolls = [0]+[1<<i for i in range(h.bit_length())]
    k = len(tolls)
    cap,links = [],[]
    for a,b,c in arcs:
        for d in tolls:
            g = len(cap)
            cap.append(c)
            for i in range(h+1-d):
                links.append((a+n*i,b+n*(i+d),g))
    links.extend((u,u+n,-1) for u in range(n*h))
    N = n*(h+1)
    x,closed,totals,stats = coupled(N,links,s,t+n*h,cap,r)
    y = [sum(totals[i:i+k]) for i in range(0,len(totals),k)]
    assert div(n,arcs,y)==[x*((i==s)-(i==t)) for i in range(n)]
    paid = sum(w*tolls[i%k] for i,w in enumerate(totals))
    assert paid<=h*x
    # Independent reachability check in the surviving graph.
    adj = [[] for _ in range(N)]
    for a,b,g in links:
        if g<0 or not closed[g]:
            adj[a].append(b)
    q = deque([s])
    seen = {s}
    while q:
        for b in adj[q.popleft()]:
            if b not in seen:
                q.append(b)
                seen.add(b)
    assert t+n*h not in seen
    d = [next((j for j in range(h+1) if v+n*j in seen),h+1) for v in range(n)]
    assert d[s]==0 and d[t]==h+1
    change = [0]*(h+2)
    big = small = 0
    for i,(u,v,c) in enumerate(arcs):
        gap = d[v]-d[u]
        if gap<=0:
            continue
        assert all(closed[k*i+j] for j,toll in enumerate(tolls) if toll<gap)
        if gap>1:
            big += c*gap
        else:
            small += c
        change[d[u]] += c
        change[d[v]] -= c
    assert r*big<=2*paid
    sums = []
    cur = 0
    for z in change[:-1]:
        cur += z
        sums.append(cur)
    assert sum(sums)==small+big
    pos = sums.index(min(sums))
    side = {v for v in range(n) if d[v]<=pos}
    den = power(2*k)*r
    assert all(f<=c*den for f,(_,_,c) in zip(y,arcs))
    return y,x,den,side,d,(big,small,paid,r),stats


def reachable(n,arcs,s):
    adj = [[] for _ in range(n)]
    for u,v,c in arcs:
        adj[u].append(v)
    side = {s}
    q = deque([s])
    while q:
        for v in adj[q.popleft()]:
            if v not in side:
                side.add(v)
                q.append(v)
    return side


def certified(n,arcs,s,t):
    """Double the budget until an actual cut or the simple-path bound suffices."""
    if t not in reachable(n,arcs,s):
        return [0]*len(arcs),0,1,0,0,0
    h = 1
    while True:
        y,x,z,side,d,charges,stats = slots(n,arcs,s,t,h)
        r = charges[-1]
        bound = sum(c for u,v,c in arcs if u in side and v not in side)
        if r*bound<=4*x or h+1>=2*(n-1):
            scale = power(max(1,max((v+c-1)//c for v,(_,_,c) in zip(y,arcs))))
            # Re-normalize to a dyadic denominator using the realized congestion.
            assert scale<=z
            return y,x,scale,h,bound,charges[1]
        h *= 2


def exact(n,arcs,s,t):
    """Integral outer loop with a residual cut certificate."""
    flow = [0]*len(arcs)
    value = 0
    record = []
    while True:
        residual,ids = [],[]
        for i,(u,v,c) in enumerate(arcs):
            if flow[i]<c:
                residual.append((u,v,c-flow[i]))
                ids.append((i,1))
            if flow[i]:
                residual.append((v,u,flow[i]))
                ids.append((i,-1))
        y,x,z,h,bound,_ = certified(n,residual,s,t)
        if not x:
            side = reachable(n,residual,s)
            assert t not in side
            assert sum(c for u,v,c in arcs if u in side and v not in side)==value
            return value,flow,side,record
        want = (x+z-1)//z
        target = [want*((i==s)-(i==t)) for i in range(n)]
        add = round_deficit(n,residual,y,z,target)
        assert div(n,residual,add)==target
        for f,(i,sign) in zip(add,ids):
            flow[i] += sign*f
        value += want
        assert div(n,arcs,flow)==[value*((i==s)-(i==t)) for i in range(n)]
        assert all(0<=v<=c for v,(_,_,c) in zip(flow,arcs))
        record.append((h,bound,want))
