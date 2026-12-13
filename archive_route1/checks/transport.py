"""M70. Follow the nonnegative part of the previous budget with a single anchor.

The returned history measures the signed interaction with the next dual.
No claim of a uniform bound is made on this quantity.
"""
from dataclasses import dataclass
from fractions import Fraction as Rat
from math import isqrt

from contract import finalize, horizon
from cut_sweep import Stats, spanning, sweep
from deficit import residual, div, mass


@dataclass
class Record:
    anchor: Rat
    interaction: Rat
    moves: int
    score: Rat
    reverse_load: Rat
    excess: Rat


def transport(n,arcs,s,t,K,*,builder=spanning,quality=1,trace=None,
              early=True,rounds=None,audit=False,precision=1,cut_trace=None):
    """Return M49 weak for rho=8, or open. Positive capacities only."""
    m = len(arcs)
    assert m and s!=t and all(1<=u<=2*K for _,_,u in arcs)
    L = horizon(m) if rounds is None else rounds
    assert isinstance(precision,int) and precision>=1
    J = 64*L*quality*precision
    r = 16*L*(isqrt(m-1)+1)
    scale = (1<<L)*16*J*r
    graph = list(arcs)+[(t,s,K)]
    cap = [u*scale for _,_,u in graph]
    T = 1 << (8*J*sum(cap)).bit_length()
    hi = [v*T for v in cap]
    old = cap
    goal = [K*((v==s)-(v==t)) for v in range(n)]

    def verify(x,den):
        trial = [Rat(4*z,5*den*scale) for z in x[:-1]]
        err = mass(residual(n,arcs,trial,goal))
        err += sum(max(0,-z,z-u) for z,(_,_,u) in zip(trial,arcs))
        return trial if 8*err<=7*K else None

    for i in range(L):
        widths = old[:-1]+[(old[-1]+r-1)//r]
        C = builder(n,graph,widths)
        base = [z*T for z in old]
        lo = [z//2 for z in base]
        if i:
            base[-1] -= hi[-1]>>(i+1)
        p,stats = [],Stats()
        x = sweep(C,widths,base,lo,hi,div(n,graph,lo),T,J,m+r*r,
                  potential_out=p,stats=stats,audit=audit)
        assert x is not None
        new = [(z+T-1)//T for z in x]
        assert all(2*y>=v and y<=u for v,y,u in zip(old,new,cap))
        c = [v-(u>>i) for v,u in zip(old,cap)]
        assert min(c)>=0
        B = Rat(-sum(z*v for z,v in zip(c,p)),T)
        if i and audit:
            # Previous circulation candidate, discounted by one half.
            comparator = [z+v*(T//2) for z,v in zip(lo,c)]
            assert comparator[-1]==base[-1]
            assert all(l<=y<=h for l,y,h in zip(lo,comparator,hi))
            assert sum(Rat((a-b)**2,(T*w)**2) for a,b,w in
                       zip(comparator,x,widths)) <= Rat(m,4)+B-Rat(stats.score,T*T)
        loss = base[-1]-x[-1]
        # At i=0 the analogous bound requires the 2K promise.
        if i:
            limit = Rat(m,4)+max(0,B)-Rat(stats.score,T*T)
            assert Rat(loss**2,(T*widths[-1])**2)<=limit
        if loss>0:
            assert sum(w*max(0,z) for w,z in zip(old,p))<=(m+r*r)*T
        if cut_trace is not None:
            from badcut import threshold
            cut = None
            if p[-1]<0:
                cut = threshold(n,arcs,s,t,i,scale,old,p,J)
                # Twice the dual lower bound via score, in grid units.
                assert T*sum(v*max(0,-z) for v,z in zip(old[:-1],p[:-1]))<=2*J*stats.score
                assert cut.width*(2*J*cut.out+cut.incoming)<=cut.area
                assert cut.area<=sum(v*(2*J*max(z,0)+max(-z,0))
                                     for v,z in zip(old[:-1],p[:-1]))
                if i and 4*L*(base[-1]-T*new[-1])>K*T*scale and all(
                        not prev[0] for prev in cut_trace):
                    a = old[-1]-(cap[-1]>>i)
                    assert 64*L*(2*J*(a-cut.out)-cut.incoming)>=15*K*scale*2*J
            cut_trace.append((4*L*(base[-1]-T*new[-1])>K*T*scale,cut))
        if trace is not None:
            # M71: only the excess past the lower end on original edges.
            excess = Rat(sum(max(0,-2*v*z-T) for v,z in zip(old[:-1],p[:-1])),2*T)
            trace.append(Record(Rat(new[-1],scale*K),B,stats.moves,
                                Rat(stats.score,T*T),
                                Rat(sum(v*max(0,-z) for v,z in zip(old,p)),T),excess))
        old = new
        if early:
            trial = verify(old,1)
            if trial is not None:
                return 'weak',trial
    final = finalize(n,graph,cap,old,L,quality,builder,T,None)
    trial = verify(*final) if final is not None else None
    return ('weak',trial) if trial is not None else ('open',None)


def exact(n,arcs,s,t,*,stats=None,**kwargs):
    """Certified M49 rho=8. Full M51 is used only on an unresolved call."""
    from deficit import maxflow
    from reference import oracle
    from balance import core

    def inner(n,a,s,t,K,rho):
        keep,_ = core(n,a,s,t)
        if keep is None:
            if stats is not None:
                stats.append('cut')
            return None
        selected = [a[i] for i in keep]
        status,x = transport(n,selected,s,t,K,**kwargs)
        if stats is not None:
            stats.append(status)
        if status=='open':
            return oracle(n,a,s,t,K,rho)
        result = [0]*len(a)
        for i,z in zip(keep,x):
            result[i] = z
        return result

    return maxflow(n,arcs,s,t,inner,rho=8)
