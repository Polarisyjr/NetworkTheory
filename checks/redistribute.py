"""M93. Pay excess rows of a stale batch with increased original widths."""
def assign(inc,width,old,err,target):
    # All flows are multiplied by J. The caller checks J*|d| <= current width.
    free = [max(0,x-2*y) for x,y in zip(width,old)]
    want = [max(0,abs(r)-2*w) for r,w in zip(err,target)]
    z = [0]*len(inc)
    for e,path in enumerate(inc):
        if not free[e]:
            continue
        for j,s in path:
            if want[j]:
                a = min(want[j],free[e])
                want[j] -= a
                z[e] += s*a*(1 if err[j]>0 else -1)
    assert not any(want)
    after = list(err)
    for path,a in zip(inc,z):
        for j,s in path:
            after[j] -= s*a
    if all(abs(x)<=2*w for x,w in zip(after,target)):
        return z
    # Only spend capacity with room on every other row. This pass gives
    # |z| <= free regardless of the overlap of the paths.
    after = list(err)
    z = [0]*len(inc)
    for e,path in enumerate(inc):
        if not free[e]:
            continue
        for j,s in path:
            amount = min(free[e],abs(after[j])-2*target[j])
            if amount<=0:
                continue
            sign = s*(1 if after[j]>0 else -1)
            for i,t in path:
                amount = min(amount,max(0,2*target[i]+sign*t*after[i]))
            if amount:
                z[e] = sign*amount
                for i,t in path:
                    after[i] -= t*z[e]
                break
    return z if all(abs(x)<=2*w for x,w in zip(after,target)) else None


def transfer(A,g):
    z = assign(g.C.inc,[A.h[e] for e in g.ids],[g.initial[e] for e in g.ids],
               [A.P.J*r for r in g.r],g.origin)
    if z is None:
        return False
    rem = [A.P.J*r for r in g.r]
    for e,path,v in zip(g.ids,g.C.inc,z):
        assert abs(v)<=g.C.width*A.h[e]
        for j,s in path:
            rem[j] -= s*v
    assert all(abs(y)<=2*w for y,w in zip(rem,g.origin))
    return True
