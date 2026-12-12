"""M65. Geometrically averaged approximate demands and one final repair."""
from fractions import Fraction as Rat

from cut_sweep import Stats, spanning, sweep
from deficit import mass, residual


def lagged(n, arcs, s, t, K, *, builder=spanning, quality=1, factor=4,
           trace=None, eager=False, audit=False, start=None):
    """Attempt one M49 call. 'open' never proves infeasibility.

    builder(n,arcs,w) returns a cut hierarchy for this single weight vector.
    No quality claim is made about the default spanning-tree heuristic.
    """
    assert K>=8*(n+len(arcs)) and quality>=1 and s!=t
    keep = [i for i,(_,_,c) in enumerate(arcs) if c]
    a = [arcs[i] for i in keep]
    u = [c for _,_,c in a]
    m = len(a)
    if not m:
        return 'open',None
    assert all(1<=c<=2*K for c in u)
    rounds = m.bit_length()
    den = (1<<rounds)-1
    J = 32*quality
    grid = 1 << max(5,(8*J*den*sum(u)).bit_length())
    b = [grid*K*((v==s)-(v==t)) for v in range(n)]
    zero = [0]*m
    cap = [c*grid for c in u]
    old = cap if start is None else [grid*start[i] for i in keep]
    widths = u
    total, envelope = zero.copy(), zero.copy()

    def solve(family,w,base,lo,hi,demand,tolerance,limit,name):
        log = Stats()
        ans = sweep(family,w,base,lo,hi,demand,grid,tolerance,limit,
                    stats=log,eager=eager,audit=audit)
        if trace is not None:
            trace.append((name,log,ans is not None))
        return ans

    for j in range(rounds):
        family = builder(n,a,widths)
        h = solve(family,widths,old,zero,cap,b,J//2,factor*m,'directed')
        if h is None:
            return 'open',None
        total = [v+(z<<j) for v,z in zip(total,h)]
        envelope = [v+(z<<j) for v,z in zip(envelope,widths)]
        old = h
        widths = [max(1,(z+grid-1)//grid) for z in h]
    assert all(z <= den*c for z,c in zip(envelope,u))
    assert all(z*grid<=c*grid+2*v+den*grid for z,c,v in zip(envelope,u,total))
    # One fixed family now suffices for every scaled symmetric correction.
    family = builder(n,a,envelope)
    bound = [grid*w//16 for w in envelope]
    lo = [-v for v in bound]
    r = residual(n,a,total,[den*v for v in b])
    num = total
    shift = 0
    for j in range((2*m-1).bit_length()):
        y = solve(family,envelope,zero,lo,bound,r,J,Rat(m,256),'repair')
        if y is None:
            return 'open',None
        num = [(z if j==0 else 2*z)+v for z,v in zip(num,y)]
        shift = j
        r = [2*z for z in residual(n,a,y,r)]
    candidate = [Rat(4*v,5*den*grid*(1<<shift)) for v in num]
    cost = mass(residual(n,a,candidate,[v//grid for v in b]))
    cost += sum(max(0,-z,z-c) for z,c in zip(candidate,u))
    if 2*cost > K:
        return 'open',None
    out = [0]*len(arcs)
    for i,z in zip(keep,candidate):
        out[i] = z
    return 'weak',out
