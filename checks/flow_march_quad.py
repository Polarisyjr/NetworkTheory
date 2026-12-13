"""Integer implementation. Arc is (tail,head,capacity,nonnegative toll).
Times are ticks. Vertex inputs are TWICE the budgets in squared ticks.
"""
from heapq import heappush, heappop
from math import isqrt
from fractions import Fraction as Q


def reach_times(n,arcs,beta):
    """Round each local root upwards to an integer. Source is 0."""
    assert len(beta)==n and beta[0]==0 and min(beta)>=0
    adj = [[] for _ in range(n)]
    for i,(u,v,c,w) in enumerate(arcs):
        assert c>0 and w>=0
        adj[u].append(i)
    version = [0]*n
    poly = [[0,0,0] for _ in range(n)]
    times = [None]*n
    order = []
    events = [(0,0,0,0)]
    while events:
        t,kind,v,sign = heappop(events)
        if times[v] is not None:
            continue
        if not kind:
            if version[v]!=sign:
                continue
            times[v] = t
            order.append(v)
            for i in adj[v]:
                _,j,c,w = arcs[i]
                if times[j] is None:
                    heappush(events,(t+w,1,j,1))
                    heappush(events,(t+w+c,1,j,-1))
            continue
        # Sum of (x-start)_+^2 - (x-end)_+^2 is A*x*x+2*B*x+C.
        a,b,h = poly[v]
        a,b,h = a+sign,b-sign*t,h+sign*t*t
        poly[v] = a,b,h
        version[v] += 1
        target = beta[v]
        def amount(x):
            return (a*x+2*b)*x+h
        assert a>=0 and a*t+b>=0 and amount(t)<=target
        if amount(t)==target:
            root = t
        elif a:
            root = (isqrt(b*b+a*(target-h))-b)//a
            root += int(amount(root)<target)
        else:
            assert b>0
            root = (target-h+2*b-1)//(2*b)
        assert root>=t and amount(root)>=target
        assert root==t or amount(root-1)<target
        heappush(events,(root,0,v,version[v]))
    return times,order


def response(n,arcs,times):
    cost2 = [0]*n
    flow = []
    for u,v,c,w in arcs:
        if times[u] is None:
            flow.append(0)
            continue
        g = max(0,times[v]-times[u]-w)
        x = min(c,g)
        flow.append(x)
        cost2[v] += x*(2*g-x)
    return flow,cost2


def upper_plane(n,arcs,F,state,rate_den=None):
    """Return twice dual value, slope (incl. -1) and additive error in tick units.
    Positive budgets on vertices reachable from the source. No unreachable nodes.
    """
    times,order = state
    assert len(order)==n and F>=0
    flow,spent = response(n,arcs,times)
    adj = [[] for _ in range(n)]
    for i,(u,v,c,w) in enumerate(arcs):
        if flow[i]:
            adj[v].append(i)
    load = [0]*n
    load[1] = F
    coef = [0]*n
    error = 0
    for v in reversed(order[1:]):
        cap = sum(flow[i] for i in adj[v])
        assert cap>0
        a = Q(load[v],cap)
        if rate_den is not None:
            a = Q(-(-a*rate_den//1),rate_den)
        coef[v] = a-1
        error += 2*(a*cap-load[v])*times[v]
        for i in adj[v]:
            load[arcs[i][0]] += a*flow[i]
    assert load[0]>=F
    return 2*F*times[1]-sum(spent),coef,error,spent


def ray_search(n,edges,profile,limit=None):
    """Test a supplied profile for maximum flow. None is inconclusive.
    Source is 0, sink is 1. All vertices must be reachable after augmentation.
    """
    from deficit import div
    from flow_order_cost import certified_cost
    F = 1+sum(c for u,v,c in edges)
    M = 8+n+len(edges)+2*F
    W = 64*M*M
    D = 1<<(M**24).bit_length()
    b = [F,-F]+[0]*(n-2)
    grid = edges+[(0,1,F)]
    arcs = [(u,v,c*D,0) for u,v,c in edges]+[(0,1,F*D,W*D)]
    cost = [0]*len(edges)+[1]
    high = M**12
    low = 0
    assert profile[0]==0 and sum(profile)==1 and min(profile)>=0
    if limit is None:
        limit = 100*M.bit_length()
    for j in range(1,limit+1):
        x = Q(high+low,2)
        beta = [0]+[1+int(x*t*D*D) for t in profile[1:]]
        state = reach_times(n,arcs,beta)
        times = state[0]
        assert None not in times
        probe,_ = response(n,arcs,times)
        residual = sum(abs(a-t*D) for a,t in zip(div(n,grid,probe),b))
        sol = None
        if 8*M*M*residual<D:
            sol = certified_cost(n,grid,b,cost,W,D,[-t for t in times],4*M*M)
        if sol is not None:
            f = sol[:-1]
            total = F-sol[-1]
            assert div(n,edges,f)==[total,-total]+[0]*(n-2)
            return f,j
        val,g,err,spent = upper_plane(n,arcs,F*D,state,M**48)
        direction = sum(a*t for a,t in zip(g,profile))
        if direction>0:
            low = x
        elif direction<0:
            high = x
        else:
            break
    return None
