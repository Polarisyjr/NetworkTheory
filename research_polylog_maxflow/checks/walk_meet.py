"""Two independent price copies with paired starts at the last selected vertex."""
from walk_height import batch,exact as outer,power,reachable
from walk_regions import Regions
from deficit import div


def gates_before_tails(n,arcs,s,t):
    """Walk backwards from t through vertices with exactly one arc each way."""
    inc = [[] for _ in range(n)]
    out = [0]*n
    for u,v,c in arcs:
        out[u] += 1
        inc[v].append(u)
    gates = []
    for u in inc[t]:
        while u not in (s,t) and len(inc[u])==out[u]==1:
            u = inc[u][0]
        if u!=t:
            gates.append(u)
    return list(dict.fromkeys(gates))


def copies(n,arcs,s,t,pivots):
    # The left copy uses original vertex IDs, reversed arcs, sink s.
    # The right copy identifies its terminal n+t with s, leaving n+t unused.
    order = list(dict.fromkeys(pivots))
    gates = set(order)
    assert all(0<=v<n and v!=t for v in gates)
    left = [(v,u,c) for u,v,c in arcs]
    to_sink = reachable(n,[(v,u,c) for u,v,c in arcs if v not in gates],t)
    right = []
    refs = []
    for i,(u,v,c) in enumerate(arcs):
        if v not in gates and v in to_sink and u!=t:
            right.append((n+u,s if v==t else n+v,c))
            refs.append(i)
    starts = [(v,n+v) for v in order if v in to_sink]
    if s not in gates and s in to_sink:
        # A bypass path exists. A final full reversed search covers it.
        starts.append((t,s))
    # Suppress vertices not reached from a start and those with no way out.
    # n+t is an isolated dummy, used only in this reachability calculation.
    edges = left+right
    dummy = n+t
    sources = [(dummy,u,1) for pair in starts for u in pair]
    live = reachable(2*n,[(u,v,c) for u,v,c in edges if u!=s]+sources,dummy)
    success = reachable(2*n,[(v,u,c) for u,v,c in edges],s)
    live &= success
    chosen = []
    ids = []
    for e,i in zip(edges,list(range(len(arcs)))+refs):
        u,v,c = e
        if u!=s and u!=v and u in live and v in live:
            chosen.append(e)
            ids.append(i)
    return chosen,ids,[job for job in starts if all(u in live for u in job)]


def trial(n,arcs,s,t,expanded,refs,starts,k,audit,regions):
    work = [(u,v,min(c,k)) for u,v,c in expanded]
    y,x,z,stats,d,prices = batch(2*n,work,n+t,s,k,audit,
                                 regions=regions,starts=starts,distances=regions is None)
    f = [0]*len(arcs)
    for i,amount in zip(refs,y):
        f[i] += amount
    assert all(0<=b<=2*z*c for b,(_,_,c) in zip(f,arcs))
    assert div(n,arcs,f)==[x*((v==s)-(v==t)) for v in range(n)]
    scale = power(max(1,max((b+c-1)//c for b,(_,_,c) in zip(f,arcs))))
    assert scale<=2*z
    return f,x,scale,stats


def fraction(n,arcs,s,t,pivots,audit=False,*,regions=Regions):
    if t not in reachable(n,arcs,s):
        return [0]*len(arcs),0,1,[]
    expanded,refs,starts = copies(n,arcs,s,t,pivots)
    assert starts
    k = power(sum(c for _,_,c in expanded))
    record = []
    while k:
        f,x,z,stats = trial(n,arcs,s,t,expanded,refs,starts,k,audit,regions)
        record.append((k,x,*stats))
        if 8*x>=k:
            return f,x,z,record
        k //= 2
    raise AssertionError("a reachable graph admits one unit")


def exact(n,arcs,s,t,pivots=None,audit=False,*,dynamic=True,forward_first=True):
    order = tuple(gates_before_tails(n,arcs,s,t) if pivots is None else pivots)
    def solve(n,arcs,s,t,audit,*,regions):
        return fraction(n,arcs,s,t,order,audit,regions=None if dynamic else regions)
    return outer(n,arcs,s,t,audit,regions=Regions,solver=solve,forward_first=forward_first)
