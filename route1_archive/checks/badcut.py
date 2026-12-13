"""M72. Extract the minimum weighted potential threshold, exact arithmetic."""
from dataclasses import dataclass


@dataclass
class Slice:
    side: set
    width: int
    out: int
    incoming: int
    out_cap: int
    in_cap: int
    exceptional: int
    area: int


def threshold(n,arcs,s,t,i,scale,old,drops,J):
    """old is scaled. drops is an exact vertex gradient, anchor last.

    Minimize 2J*out + incoming over levels (p_t,p_s]. The anchor
    is omitted except when reconstructing the input vertex potential.
    """
    assert len(arcs)+1==len(old)==len(drops) and J>=1
    assert s!=t and drops[-1]<0 and scale%(1<<i)==0
    adj = [[] for _ in range(n)]
    for e,(a,b,_) in enumerate(arcs):
        adj[a].append((e,b,1))
        adj[b].append((e,a,-1))
    p = [None]*n
    p[t],p[s] = 0,-drops[-1]
    stack = [t,s]
    for v in [s]+list(range(n)):
        if p[v] is None:
            p[v] = 0
            stack.append(v)
        while stack:
            a = stack.pop()
            for e,b,sign in adj[a]:
                val = p[a]-sign*drops[e]
                if p[b] is None:
                    p[b] = val
                    stack.append(b)
                else:
                    assert p[b]==val
    order = sorted(range(n),key=p.__getitem__,reverse=True)
    seen = set()
    f = r = area = 0
    best = None
    for k,v in enumerate(order):
        if p[v]<=0:
            break
        seen.add(v)
        for e,b,sign in adj[v]:
            if b==v:
                continue
            if (sign==1) == (b not in seen):
                f += sign*old[e]
            else:
                r -= sign*old[e]
        span = min(p[s],p[v])-max(0,p[order[k+1]])
        if span>0:
            value = 2*J*f+r
            area += span*value
            if best is None or value<best[0]:
                best = value,k,f,r
    _,k,f,r = best
    side = set(order[:k+1])
    assert s in side and t not in side
    F = R = X = 0
    for e,(a,b,u) in enumerate(arcs):
        if a in side and b not in side:
            F += scale*u
        if a not in side and b in side:
            R += scale*u
            if 2*(1<<i)*old[e]>=3*scale*u:
                X += scale*u
    return Slice(side,p[s],f,r,F,R,X,area)
