"""M92. Test old tree capacity as a reserve for changed widths and boundary slack."""
def min_tree(C,weights,lap,excluded,root):
    """Minimum lap(S)+capacity of S in the induced forest, S excludes root."""
    cost = [[0,z] for z in lap]
    total = 0
    for i,p in enumerate(C.parent):
        if i in excluded:
            continue
        a,b = cost[i]
        if p<0 or p in excluded:
            total += a if i==root else min(a,b)
        else:
            w = weights[i]
            cost[p][0] += a if i==root else min(a,b+w)
            cost[p][1] += a+w if i==root else min(a+w,b)
    return total


def boundary(A,g):
    f = g.frozen
    P = f.P
    t = [f.labels.get(i,x) for i,x in enumerate(P.t)]
    lap = [f.lap.get(i,P.degree[i]*v-P.rhs[i]) for i,v in enumerate(t)]
    weights = [w*P.height for w in P.w[len(A.h):]]
    excluded = {i for i,x in enumerate(t) if x>P.height}
    return min_tree(A.base.C,weights,lap,excluded,P.root)==0


def capacity(A,g):
    load = [0]*len(A.base.r)
    old = A.labels.w[len(A.h):]
    for e,w in g.initial.items():
        loss = max(0,w-2*A.h[e])
        if loss:
            for j,_ in A.base.C.inc[e]:
                load[j] += loss
    ok = all(x<=2*w for x,w in zip(load,old))
    growth = all(A.P.J*abs(r)<=2*w for r,w in zip(g.r,g.origin))
    return ok,growth


def rescue(A,transfer_depth=None):
    w = A.work
    for g in A.stack:
        if g.stale:
            ok,growth = capacity(A,g)
            if not growth and transfer_depth is not None:
                from redistribute import transfer
                growth = transfer(A,g)
                w.transfers += int(growth)
            w.shrink_fail += int(not ok)
            w.growth_fail += int(not growth)
    for g in A.stack[:-1]:
        if g.frozen.bad and not boundary(A,g):
            w.boundary_fail += 1
    return not (w.shrink_fail or w.growth_fail or w.boundary_fail)
