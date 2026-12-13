"""M67. Static hierarchy refresh and one terminal undirected repair."""
from fractions import Fraction as Rat

from cut_sweep import Stats, spanning, sweep
from deficit import mass, residual
from harmonic import Log, Potential
from smooth import violating_cut


def core(n,arcs,s,t):
    out,back = [[] for _ in range(n)],[[] for _ in range(n)]
    for a,b,u in arcs:
        if u:
            out[a].append(b)
            back[b].append(a)

    def reach(adj,source):
        seen = {source}
        todo = [source]
        for v in todo:
            for z in adj[v]:
                if z not in seen:
                    seen.add(z)
                    todo.append(z)
        return seen

    left = reach(out,s)
    if t not in left:
        return None,left
    vertices = left & reach(back,t)
    keep = [i for i,(a,b,u) in enumerate(arcs)
            if u and a!=b and a in vertices and b in vertices]
    return keep,(vertices,left-vertices)


def repair(n,arcs,s,t,K,quality,builder,total,widths,den,trace=None):
    """Here total/den is the provisional budget. widths has the same units as total."""
    J = 32*quality
    grid = 1 << max(5,(8*J*sum(widths)).bit_length())
    m = len(arcs)
    zero = [0]*m
    goal = [K*((v==s)-(v==t)) for v in range(n)]
    b = [v*den*grid for v in goal]
    num = [x*grid for x in total]
    r = residual(n,arcs,num,b)
    C = builder(n,arcs,widths)
    bound = [v*grid//16 for v in widths]
    lo = [-v for v in bound]
    for j in range((2*m-1).bit_length()):
        log = Stats()
        y = sweep(C,widths,zero,lo,bound,r,grid,J,Rat(m,256),stats=log)
        if trace is not None:
            trace.append(('repair',log))
        if y is None:
            return None
        num = [(z if j==0 else 2*z)+v for z,v in zip(num,y)]
        r = [2*z for z in residual(n,arcs,y,r)]
    candidate = [Rat(4*v,5*den*grid*(1<<j)) for v in num]
    cost = mass(residual(n,arcs,candidate,goal))
    cost += sum(max(0,-z,z-c) for z,(_,_,c) in zip(candidate,arcs))
    return candidate if 2*cost<=K else None


def balance(n,arcs,s,t,K,*,builder=spanning,quality=1,trace=None,passes=None,
            limit=None,audit=False,early=True,average=True):
    """Return 'weak' only after checking the M49 inequality. No guarantee on 'open'."""
    assert n>=2 and s!=t and K>=8*(n+len(arcs)) and quality>=1
    assert all(0<=u<=2*K and isinstance(u,int) for _,_,u in arcs)
    keep,cut = core(n,arcs,s,t)
    if keep is None:
        return 'cut',cut
    vertices,dead = cut
    a = [arcs[i] for i in keep]
    m = len(a)
    P = Potential(n,a,s,t,K,16*quality)
    h = P.current()
    total,envelope = [0]*m,[0]*m
    if passes is None:
        passes = m.bit_length()+1
    den = 0
    good = True

    def finish(x):
        ans = [0]*len(arcs)
        for i,z in zip(keep,x):
            ans[i] = z
        return 'weak',ans

    for j in range(passes):
        log = Log()
        old = h
        C = builder(n,a,h)
        h = P.run(C,log=log,audit=audit,limit=limit)
        if trace is not None:
            trace.append(('potential',log))
        charge = sum(u*max(0,P.p[i]-P.p[j]) for i,j,u in a)
        if charge < 2*K*(P.p[s]-P.p[t]):
            side = violating_cut(n,a,[-v for v in P.p],2*K,s,t)
            side = (side & vertices) | dead
            assert s in side and t not in side
            assert sum(c for i,j,c in arcs if i in side and j not in side)<2*K
            return 'cut',side
        if h is None:
            return 'open',None
        if early and not log.steps:
            x = repair(n,a,s,t,K,quality,builder,h,h,P.T,trace)
            if x is not None:
                return finish(x)
        num,divisor = log.lag
        good = good and 16*quality*num<=divisor
        power = den+1
        total = [x+power*y for x,y in zip(total,h)]
        envelope = [x+power*y for x,y in zip(envelope,old)]
        den += power
        if average and den>=m:
            if trace is not None:
                trace.append(('lag-certified' if good else 'lag-unverified',den))
            x = repair(n,a,s,t,K,quality,builder,total,envelope,den*P.T,trace)
            if x is not None:
                return finish(x)
    return 'open',None


def exact(n,arcs,s,t,*,stats=None,limit=None,**kwargs):
    """M49 with a full M51 fallback on 'open'. Always check the final cut."""
    from deficit import maxflow
    from reference import oracle

    def inner(n,a,s,t,K,rho):
        log = []
        status,x = balance(n,a,s,t,K,trace=log,limit=limit,**kwargs)
        if stats is not None:
            stats.append((status,log))
        if status=='open':
            return oracle(n,a,s,t,K,rho)
        return x if status=='weak' else None

    return maxflow(n,arcs,s,t,inner,rho=2)
