"""Adaptive two-tree circuits with shared leaf prices on directed graphs."""
from heapq import heappush, heappop
from walk_pack import Batch,Circuit,power


def shortest(n, arcs, source, prices, reverse=False):
    adj = [[] for _ in range(n)]
    for i,(a,b,_) in enumerate(arcs):
        if reverse:
            a,b = b,a
        adj[a].append((b,i))
    prev = [None]*n
    dist = [None]*n
    dist[source] = 0
    heap = [(0,source)]
    while heap:
        d,a = heappop(heap)
        if d != dist[a]:
            continue
        for b,i in adj[a]:
            t = d+prices[i]
            if dist[b] is None or dist[b]>t:
                dist[b],prev[b] = t,(a,i)
                heappush(heap,(t,b))
    return dist,prev


def segments(net, prev, source, reverse):
    # Exact-length jumps 1,2,4,... followed by a binary expansion per vertex.
    jumps = [prev]
    for _ in range(1,(len(prev)-1).bit_length()):
        row = []
        for item in jumps[-1]:
            if item is None or jumps[-1][item[0]] is None:
                row.append(None)
                continue
            a,i = item
            b,j = jumps[-1][a]
            row.append((b,net.gate('sum',i,j) if reverse else net.gate('sum',j,i)))
        jumps.append(row)
    roots = []
    for v in range(len(prev)):
        path = []
        for row in reversed(jumps):
            if row[v] is not None:
                v,i = row[v]
                path.append(i)
        if path:
            assert v==source
        roots.append(net.join('sum',path if reverse else path[::-1]))
    return roots


def two_trees(n,arcs,s,t,prices,prev):
    net = Circuit(arcs)
    _,nxt = shortest(n,arcs,t,prices,True)
    prefix = segments(net,prev,s,False)
    suffix = segments(net,nxt,t,True)
    group = []
    for i,(a,b,_) in enumerate(arcs):
        if a!=s and prefix[a] is None or b!=t and suffix[b] is None:
            continue
        group.append(net.join('sum',[g for g in (prefix[a],i,suffix[b]) if g is not None]))
    return net,net.join('min',group)


def adaptive(n,arcs,s,t,constant=False,audit=False):
    m = len(arcs)
    if not m:
        return [],0,1,0
    M = sum(c for a,b,c in arcs)
    L = 4*(M.bit_length()+1) if constant else M.bit_length()+3
    h = (n-1).bit_length()
    depth = 2*h+2+m.bit_length()
    size = 4*m+4*n*h
    H,D,J = 1<<L,power(4*(depth+1)),power(64*size*m*L)
    charged = [0]*m
    result = [0]*m
    prices = [1]*m
    runs = total = amount = 0
    while True:
        dist,prev = shortest(n,arcs,s,prices)
        if dist[t] is None or 2*dist[t]>=H:
            break
        net,r = two_trees(n,arcs,s,t,prices,prev)
        assert len(net.kind)<=size and max(net.depth)<=depth
        b = Batch(net,r,False,params=(L,D,J),carried=charged)
        assert dist[t]<=b.price[r]<=2*dist[t]<H
        limit = min(H,4*dist[t]) if constant else H
        old = sum(prices)
        y,f,z = b.run(limit)
        assert z==J*power(L)
        runs += 1
        assert runs<=m*L
        amount += f
        total += sum(b.charge[:m])
        if audit:
            assert sum(b.charge[:m])<=2*b.charge[r]+4*size*min(H,limit)
        for i,(_,_,c) in enumerate(arcs):
            charged[i] += b.used[i]
            result[i] += y[i]
            assert result[i]<=charged[i]<=L*J*c
            prices[i] = b.price[i]
            assert prices[i]==1 << (charged[i]//(c*J))
        assert sum(prices)>old
        if audit:
            assert J*sum(c*(prices[i]-1) for i,(_,_,c) in enumerate(arcs))<=total
    return result,amount,J*power(L),runs


def exact(n, arcs, s, t, constant=False, audit=False):
    """Repeat the adaptive solver with integral Euler rounding until cut equality."""
    from deficit import div, round_deficit
    flow = [0]*len(arcs)
    value = batches = builds = 0
    while True:
        res, refs = [], []
        for i,(a,b,c) in enumerate(arcs):
            if flow[i]<c:
                res.append((a,b,c-flow[i]))
                refs.append((i,1))
            if flow[i]:
                res.append((b,a,flow[i]))
                refs.append((i,-1))
        y,f,z,count = adaptive(n,res,s,t,constant,audit)
        if not f:
            distances,_ = shortest(n,res,s,[1]*len(res))
            side = {i for i,d in enumerate(distances) if d is not None}
            assert t not in side and s in side
            assert sum(c for a,b,c in arcs if a in side and b not in side)==value
            return value,flow,side,batches,builds
        wanted = (f+z-1)//z
        demand = [0]*n
        demand[s],demand[t] = wanted,-wanted
        add = round_deficit(n,res,y,z,demand)
        assert div(n,res,add)==demand
        for (i,sign),h in zip(refs,add):
            flow[i] += sign*h
        value += wanted
        assert all(0<=x<=c for x,(_,_,c) in zip(flow,arcs))
        assert div(n,arcs,flow)==[value*((i==s)-(i==t)) for i in range(n)]
        batches += 1
        builds += count
