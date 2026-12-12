"""M68-M69. Halve divergence, preserve a certified fraction of edge budgets.

A price on artificial upper bounds is the remaining obstruction.
The solver never reads an optimal flow. Optional certificates are checked
outside the routine.
"""
from dataclasses import dataclass
from fractions import Fraction as Rat
from heapq import heappop, heappush

from cut_sweep import Stats, spanning, sweep
from deficit import div, mass, residual


@dataclass
class Epoch:
    before: list
    after: list
    step: list
    overflow: list
    stats: Stats


def horizon(m):
    return 4*(16*(m+1)-1).bit_length()


def contract(C,arcs,n,old,cap,J,grid,*,audit=False):
    """All capacities have already been multiplied by the common scale Q."""
    x = [v*grid for v in old]
    lo = [v//2 for v in x]
    hi = [min(2*v,c*grid) for v,c in zip(x,cap)]
    b = div(n,arcs,lo)
    p = []
    log = Stats()
    f = sweep(C,old,x,lo,hi,b,grid,J,len(arcs),stats=log,
              reciprocal=p,audit=audit)
    assert f is not None
    # Round UP. No loss in the inverse inequality, or in the lower bound.
    new = [(z+grid-1)//grid for z in f]
    # If f had been rounded down to a grid point that is exactly integral
    # despite a nonzero fractional part, recompute the true ceiling.
    pressure = []
    for i,(z,w,c) in enumerate(zip(p,old,cap)):
        bound = min(2*w,c)
        d = grid-w*z
        v = bound if d<=0 else min(bound,max((w+1)//2,(w*grid+d-1)//d))
        assert new[i]<=v<=new[i]+1
        new[i] = v
        price = max(Rat(0),Rat(z,grid)-Rat(1,w)+Rat(1,bound))
        pressure.append(price)
        assert Rat(1,v)<=Rat(1,w)-Rat(z,grid)+price
    assert sum(max(0,z)*w for w,z in zip(old,p))<=len(old)*grid
    assert all(2*v>=w and v<=min(2*w,c) for v,w,c in zip(new,old,cap))
    return Epoch(old,new,p,pressure,log)


def finalize(n,a,initial,last,L,quality,builder,grid,logs):
    """Repair toward D(initial)/2^L. Returns scaled numerators and denominator."""
    J = 32*quality
    C = builder(n,a,last)
    zero = [0]*len(a)
    bound = [grid*w//16 for w in last]
    lo = [-v for v in bound]
    num = [z*grid for z in last]
    b = div(n,a,[v*(grid>>L) for v in initial])
    r = residual(n,a,num,b)
    for j in range(L):
        log = Stats()
        y = sweep(C,last,zero,lo,bound,r,grid,J,Rat(len(a),256),stats=log)
        if logs is not None:
            logs.append(log)
        if y is None:
            return None
        num = [(z if j==0 else 2*z)+v for z,v in zip(num,y)]
        r = [2*v for v in residual(n,a,y,r)]
    return num,grid<<(L-1)


def run(n,arcs,s,t,K,*,quality=1,builder=spanning,trace=None,logs=None,
        audit=False,early=True,rounds=None):
    """Return 'weak' only after checking the M49 score with rho=16(L+1).

    All input capacities must be positive; callers can remove zeros.
    K may be smaller than M49's normalization in a standalone diagnostic.
    """
    m = len(arcs)
    assert m and s!=t and all(1<=u<=2*K for _,_,u in arcs)
    count = 1 << (m-1).bit_length()
    assert K%count==0 and K>0
    L = horizon(m) if rounds is None else rounds
    rho = 16*(L+1)
    a = list(arcs)+[(t,s,K//count)]*count
    J = 64*quality*L
    Q = (1<<L)*(16*J)
    cap = [c*Q for _,_,c in a]
    grid = 1 << max(L, (32*J*sum(cap)).bit_length())
    old = cap
    goal = [K*((v==s)-(v==t)) for v in range(n)]

    def candidate(num,den):
        flow = [Rat(4*z,5*den*Q) for z in num[:m]]
        err = mass(residual(n,arcs,flow,goal))
        err += sum(max(0,-x,x-c) for x,(_,_,c) in zip(flow,arcs))
        return flow if rho*err<=(rho-1)*K else None

    for _ in range(L):
        C = builder(n,a,old)
        row = contract(C,a,n,old,cap,J,grid,audit=audit)
        if trace is not None:
            trace.append(row)
        old = row.after
        if early:
            x = candidate(old,1)
            if x is not None:
                return 'weak',x
    final = finalize(n,a,cap,old,L,quality,builder,grid,logs)
    x = candidate(*final) if final is not None else None
    return ('weak',x) if x is not None else ('open',None)


def path_certificate(n,arcs,s,t,K,trace):
    """A posteriori s-t path length, with all prices rounded upward.

    A finite path bounds the final total anchor weight. This calculation
    does not assume a witness, a good hierarchy, or optimality.
    """
    m = len(arcs)
    count = len(trace[0].before)-m
    Q = trace[0].before[0]//arcs[0][2]
    # One price unit is 1/(m*epochs*K) in unscaled physical lengths.
    den = max(1,m*len(trace))*K
    adj = [[] for _ in range(n)]
    for i,(u,v,c) in enumerate(arcs):
        length = (den+c-1)//c
        for row in trace:
            p = row.overflow[i]
            length += (den*Q*p.numerator+p.denominator-1)//p.denominator
        adj[u].append((v,length))
    dist = [None]*n
    dist[s] = 0
    heap = [(0,s)]
    while heap:
        d,v = heappop(heap)
        if d!=dist[v]:
            continue
        for z,l in adj[v]:
            if dist[z] is None or dist[z]>d+l:
                dist[z] = d+l
                heappush(heap,(d+l,z))
    if dist[t] is None:
        return 0
    price = Rat(count,K)+Rat(dist[t],den)
    for row in trace:
        p = row.overflow[-1]
        price += Rat((den*Q*p.numerator+p.denominator-1)//p.denominator,den)
    lower = count/price
    assert lower<=Rat(sum(trace[-1].after[m:]),Q)
    return lower
