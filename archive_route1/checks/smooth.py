"""M57 residual distance interpolation and a global box projection."""
from fractions import Fraction as Rat

from reference import distances


def extension(n, arcs, x, h, s, t, L):
    """Ratio of two residual distances, rounded down. No exact flow needed."""
    edges = []
    for (a,b,u),v,w in zip(arcs,x,h):
        if v < u:
            edges.append((a,b,u-v,int(v >= w),0,0))
        if v:
            edges.append((b,a,v,1,0,0))
    ds = distances(n,edges,s)
    dt = distances(n,[(b,a,c,l,i,j) for a,b,c,l,i,j in edges],t)
    if ds[t] == n:
        return None, {v for v in range(n) if ds[v] < n}
    assert ds[t] > 0
    p = [L if a == n else 0 if b == n else (L*a)//(a+b) for a,b in zip(ds,dt)]
    assert p[s] == 0 and p[t] == L
    for a,b,_,l,_,_ in edges:
        if p[b] > p[a]:
            assert l == 1
            width = max(ds[a]+dt[a],ds[b]+dt[b])
            assert width >= ds[t] and (p[b]-p[a]-1)*width <= L
    return p, ds[t]


def violating_cut(n, arcs, p, target, s=None, t=None):
    """Return a capacity cut from an infeasible projected halfspace."""
    diffs = [0]*n
    for a,b,u in arcs:
        if p[b] > p[a]:
            diffs[a] += u
            diffs[b] -= u
    order = sorted(range(n),key=p.__getitem__)
    z = 0
    for j,v in enumerate(order[:-1]):
        z += diffs[v]
        separates = s is None or p[s] <= p[v] < p[t]
        if separates and p[v] < p[order[j+1]] and z < target:
            return set(order[:j+1])
    raise AssertionError('No separating threshold')


def smooth_step(n, arcs, s, t, K, result, h, x, weights, grid, L, *, witness=None, residual=None, extend=True):
    """Return a new integer numerator, a certified score, and optional cut."""
    expanded, local, budget = (arcs,result.flow,h) if residual is None else residual
    p, d = extension(n,expanded,local,budget,s,t,L)
    if p is None:
        return None,0,d,None
    assert d >= result.label[t]
    items, room_sum, S = [],0,0
    margin = grid*L*(2*K-result.value)
    for i, ((a,b,u),f,w) in enumerate(zip(arcs,result.flow,weights)):
        z = p[b]-p[a]
        if not ((z>0 and f<u) or (z<0 and f)):
            continue
        room = grid*u-x[i] if z>0 else x[i]
        margin += z*(grid*f-x[i])
        room_sum += abs(z)*room
        S += w*z*z
        items.append((room,w,z,i))
    assert 2*margin >= grid*K*L
    if room_sum < margin:
        return None,0,violating_cut(n,arcs,p,2*K,s,t),None
    # The exact multiplier would meet the evidence plane. Round toward zero.
    items.sort(key=lambda e: Rat(e[0],e[1]*abs(e[2])))
    remaining, slope = margin, S
    for room,w,z,i in items:
        if remaining*w*abs(z) <= slope*room:
            break
        remaining -= room*abs(z)
        slope -= w*z*z
    multiplier = remaining//slope
    assert multiplier >= 1
    y = x.copy()
    used = 0
    for room,w,z,i in items:
        move = min(room, w*abs(z)*multiplier)
        y[i] += move if z>0 else -move
        used += abs(z)*move
    assert 2*used >= margin and used <= margin
    if witness is not None:
        assert sum(z*(witness[i]*grid-x[i]) for _,_,z,i in items) >= margin
    if extend:
        for i,(a,b,c) in enumerate(arcs):
            move = weights[i]*multiplier*(p[b]-p[a])
            y[i] = min(grid*c,max(0,x[i]+move))
    # Score is a lower bound on the decrease, in units of 1/grid^2.
    score = max(margin*margin//(4*S),sum((v-z)**2//w for v,z,w in zip(y,x,weights) if w))
    return y, score, None, [multiplier*v for v in p]
