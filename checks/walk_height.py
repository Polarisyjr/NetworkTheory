"""One distance label per vertex, charged to the actual stale heap entries."""
from math import isqrt
from heapq import heappush,heappop
from blocking import Node
from walk_pack import power
from walk_trees import shortest
from walk_slots import reachable
from deficit import div,round_deficit


def batch(n,arcs,s,t,guess,audit=False,*,refresh=True,regions=None):
    m = len(arcs)
    M = sum(c for u,v,c in arcs)
    assert s!=t and 0<guess<=2*M
    H = power(16*M)
    roots = [isqrt(c-1)+1 for _,_,c in arcs]
    total = sum(roots)
    prices = [max(1,(H*guess)//(16*total*w)) for w in roots]
    seeded = hasattr(regions,"seed")
    if seeded:
        prices = regions.seed(n,arcs,s,t,H,guess,prices)
    mass = sum(p*c for p,(_,_,c) in zip(prices,arcs))
    assert 16*mass<=16*M+H*guess
    result = run(n,arcs,s,t,H,prices,audit,refresh=refresh,regions=regions)
    factor = 64 if seeded else 32 if regions else 16
    assert result[3][2]*guess<=factor*total**2
    return result


def run(n,arcs,s,t,H,initial,audit=False,*,refresh=True,regions=None):
    """Start with full quotas and supplied positive prices, for snapshot tests."""
    m = len(arcs)
    M = sum(c for _,_,c in arcs)
    loc = regions(n,arcs,s,t,audit) if regions else None
    unit = loc.scale if loc else 1
    H *= unit
    prices = [unit*p for p in initial]
    mass = sum(p*c for p,(_,_,c) in zip(prices,arcs))
    d = [0]*n
    tree = [Node(i) for i in range(n)]
    left = [c for u,v,c in arcs]
    used = [0]*m
    out = [[] for _ in range(n)]
    watch = [[] for _ in range(n)]
    active = [None]*n
    generation = [0]*n
    rebuilds = last = 0
    x = moves = lifts = stale = events = 0
    retries = [0]*m

    def detach(u):
        i = active[u]
        left[i] = tree[u].cut()
        active[u] = None
        return i

    def publish(u,v,i):
        if loc:
            loc.saved[i] = loc.epoch[v]
        heappush(out[u],(d[v]+(3 if loc else 4)*prices[i],i))

    def lift(u,new):
        assert new>=d[u]
        d[u] = new
        while watch[u] and watch[u][0][0]<new:
            _,a,tag = heappop(watch[u])
            if active[a] is not None and generation[a]==tag:
                detach(a)

    def repair(j):
        best = loc.repair(j,H,d,prices)
        for v in best:
            if active[v] is not None:
                detach(v)
            out[v].clear()
        for v,new in best.items():
            lift(v,new)
        for u in best:
            for i in loc.rows[u]:
                _,v,_ = arcs[i]
                if u!=v:
                    publish(u,v,i)
        loc.note(j,d,prices)

    def rebuild():
        for u in range(n):
            if active[u] is not None:
                detach(u)
            out[u].clear()
            watch[u].clear()
        dist,_ = shortest(n,arcs,t,prices,True)
        for v,a in enumerate(dist):
            new = H if a is None else min(H,4*a)
            assert new>=d[v]
            d[v] = new
        for i,(u,v,_) in enumerate(arcs):
            if u!=v:
                publish(u,v,i)

    def check():
        if loc:
            loc.check(d,prices)
        for u in range(n):
            if out[u] and not loc:
                assert d[u]<=out[u][0][0]
            for b,i in out[u]:
                assert max(b,d[u])<=d[arcs[i][1]]+4*prices[i]
            if active[u] is not None:
                i = active[u]
                assert d[u]>=d[arcs[i][1]]+prices[i]

    rebuild()
    if loc:
        loc.note(0,d,prices)
    pushes = 0
    while d[s]<H:
        if not loc and refresh and stale-last>=m:
            rebuild()
            last = stale
            rebuilds += 1
            continue
        if audit:
            check()
        u = tree[s].root().i
        if u==t:
            root = tree[s]
            root.access()
            delta = root.minimum
            assert 0<delta<=M
            root.sub(delta)
            x += delta
            pushes += 1
            while root.minimum==0:
                z = root
                while True:
                    z.push()
                    if z.l and z.l.minimum==0:
                        z = z.l
                    elif not z.val:
                        break
                    else:
                        z = z.r
                a = z.i
                i = detach(a)
                _,v,c = arcs[i]
                _,chosen = heappop(out[a])
                assert not left[i] and chosen==i
                left[i] = c
                used[i] += c
                prices[i] *= 2
                publish(a,v,i)
                events += 1
                root.access()
            continue

        assert active[u] is None and d[u]<H
        hit = None
        row = out[u]
        while row and row[0][0]<H:
            b,i = row[0]
            v = arcs[i][1]
            if b>=d[v]+2*prices[i]:
                break
            heappop(row)
            hit = loc.charge(i,d,prices) if loc else None
            publish(u,v,i)
            stale += 1
            retries[i] += 1
            if hit is not None:
                repair(hit)
                break
        if hit is not None:
            continue
        new = max(d[u],min(H,row[0][0])) if row else H
        assert new>=d[u]
        if new>d[u]:
            lift(u,new)
            lifts += 1
        if new<H:
            b,i = row[0]
            v = arcs[i][1]
            assert v!=u and d[u]>=d[v]+2*prices[i]
            generation[u] += 1
            active[u] = i
            tree[u].link(tree[v],left[i])
            heappush(watch[v],(d[u]-prices[i],u,generation[u]))
            moves += 1

    if audit:
        check()
    for u,i in enumerate(active):
        if i is not None:
            detach(u)
    y = [a+c-l for a,(_,_,c),l in zip(used,arcs,left)]
    assert div(n,arcs,y)==[x*((i==s)-(i==t)) for i in range(n)]
    assert all(b*(1 if loc else 2)*p*unit<=H for b,p in zip(retries,initial))
    volume = loc.work if loc else 0
    assert moves<=m*(1+rebuilds)+stale+events+volume
    assert rebuilds<=pushes<=events
    if refresh and not loc:
        assert stale<=(2*rebuilds+2)*m
    assert all(d[u]<=d[v]+4*p for (u,v,_),p in zip(arcs,prices))
    final = sum(c*p for (_,_,c),p in zip(arcs,prices))
    assert final<=mass+H*x
    z = power(max(1,max((a+c-1)//c for a,(_,_,c) in zip(y,arcs))))
    assert z<=power((H//unit).bit_length())
    stats = (moves,lifts,stale,events,max(retries))
    stats += loc.stats(stale) if loc else (rebuilds,)
    return y,x,z,stats,[a//unit for a in d],[p//unit for p in prices]


def fraction(n,arcs,s,t,audit=False,*,regions=None):
    if t not in reachable(n,arcs,s):
        return [0]*len(arcs),0,1,[]
    k = power(sum(c for _,_,c in arcs))
    record = []
    while k:
        work = [(u,v,min(k,c)) for u,v,c in arcs]
        y,x,z,stats,d,prices = batch(n,work,s,t,k,audit,regions=regions)
        record.append((k,x,*stats))
        if 8*x>=k:
            return y,x,z,record
        k //= 2
    raise AssertionError('a reachable graph admits one unit')


def exact(n,arcs,s,t,audit=False,*,regions=None):
    flow = [0]*len(arcs)
    value = 0
    records = []
    while True:
        residual,ids = [],[]
        for i,(u,v,c) in enumerate(arcs):
            if flow[i]<c and (not regions or (u!=t and v!=s and u!=v)):
                residual.append((u,v,c-flow[i]))
                ids.append((i,1))
            if flow[i] and (not regions or (v!=t and u!=s and u!=v)):
                residual.append((v,u,flow[i]))
                ids.append((i,-1))
        y,x,z,r = fraction(n,residual,s,t,audit,regions=regions)
        if not x:
            side = reachable(n,residual,s)
            assert t not in side
            assert sum(c for u,v,c in arcs if u in side and v not in side)==value
            return value,flow,side,records
        want = (x+z-1)//z
        target = [want*((i==s)-(i==t)) for i in range(n)]
        add = round_deficit(n,residual,y,z,target)
        assert div(n,residual,add)==target
        for f,(i,sign) in zip(add,ids):
            flow[i] += sign*f
        value += want
        assert div(n,arcs,flow)==[value*((i==s)-(i==t)) for i in range(n)]
        assert all(0<=v<=c for v,(_,_,c) in zip(flow,arcs))
        records.append(r)
