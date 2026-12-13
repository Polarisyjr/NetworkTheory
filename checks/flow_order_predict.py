"""Numerical suggestions for vertex orders. Check dual gains and flows exactly."""

import numpy as np
from flow_box_angle import sweep as find_cut

from flow_order import bfs
from flow_order_cost import dual2,price_step
from deficit import mass,residual,div,round_deficit


def price_trial(n,e,target,scaled=1<<12,limit=32,newton=True,direct=True):
    b = [target*scaled,-target*scaled]+[0]*(n-2)
    edges = [(a,v,u*scaled) for a,v,u in e]
    x = [0]*len(e)
    p = [0]*n
    val,y = dual2(edges,b,x,p)
    D = np.zeros((n,len(e)))
    for i,(a,v,u) in enumerate(edges):
        D[a,i]+=1
        D[v,i]-=1
    inv = np.linalg.pinv(D@D.T,rcond=1e-13)
    wins = [0]*5

    def complete(y):
        if mass(residual(n,edges,y,b))<scaled:
            demand = [target,-target]+[0]*(n-2)
            f = round_deficit(n,e,y,scaled,demand)
            assert div(n,e,f)==demand
            return f
        return None

    for j in range(1,limit+1):
        d = residual(n,edges,y,b)
        load = np.array(d,float)
        orders = [bfs(n,edges,b,y),bfs(n,edges,b,y,True),(-inv@load).tolist()]
        suggestions = []
        if newton and j>1:
            # A small positive conductance keeps the inactive arcs connected.
            r = np.array([1. if 0<w<u else 1/(n+1) for w,(a,v,u) in zip(y,edges)])
            step = np.linalg.pinv((D*r)@D.T,rcond=1e-13)@load
            orders.append((-step).tolist())
            # Also try the direct price change, limiting the amount by bisection.
            if direct and max(abs(step))>0:
                lo,hi = 0.,1.
                for _ in range(28):
                    t = (lo+hi)/2
                    z = np.clip(D.T@(np.array(p,float)+step*t),0,
                                np.array([u for _,_,u in edges]))
                    if (np.array(b)-D@z)@step>0:
                        lo = t
                    else:
                        hi = t
                q = [round(float(s)*hi) for s in step]
                suggestions.append((4,q,0))
        for k,order in enumerate(orders):
            cut,q,z,lb = price_step(n,edges,b,x,p,order)
            if cut is not None:
                return 'cut',cut,j,wins
            suggestions.append((k,q,lb))
        best = val
        for k,q,lb in suggestions:
            shift = q[1]
            pp = [a+t-shift for a,t in zip(p,q)]
            vv,yy = dual2(edges,b,x,pp)
            assert k==4 or vv-val>=2*lb
            f = complete(yy)
            if f is not None:
                wins[k] += 1
                return 'flow',f,j,wins
            if vv>best:
                best,by,bp,chosen = vv,yy,pp,k
        if best==val:
            break
        wins[chosen] += 1
        y,p,val = by,bp,best
        cut = find_cut(n,e,p,target)
        if cut is not None:
            return 'cut',cut,j,wins
    return 'miss',mass(residual(n,edges,y,b))/scaled,j,wins


def search(n,e,**options):
    """Search with only proved lower/upper bounds. A miss yields no verdict."""
    lo,hi = 0,sum(u for a,v,u in e if a==0 and v!=0)
    f,cut = [0]*len(e),{0}
    stats = []
    while lo<hi:
        target = (lo+hi+1)//2
        kind,obj,j,wins = price_trial(n,e,target,**options)
        stats.append((target,kind,j))
        if kind=='flow':
            lo,f = target,obj
        elif kind=='cut':
            cut = obj
            hi = sum(u for a,v,u in e if a in cut and v not in cut)
            assert 0 in cut and 1 not in cut and lo<=hi<target
        else:
            return None,stats
    assert div(n,e,f)==[lo,-lo]+[0]*(n-2)
    assert all(0<=t<=u for t,(_,_,u) in zip(f,e))
    assert lo==sum(u for a,v,u in e if a in cut and v not in cut)
    return (lo,f,cut),stats
