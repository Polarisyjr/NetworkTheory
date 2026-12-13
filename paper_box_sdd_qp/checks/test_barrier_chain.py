"""Scalar shooting diagnostic for sequential discovery on a shunted path.
The identical source arcs are aggregated. The proof uses no floating point.
"""
from math import hypot

R = 1/64
DELTA = 1/4096
DROP = .75*R/2


def drain(p,selected):
    # Solve phi'(1/2 - y) = -p, continuing the gradient linearly if clipped.
    b = (1-R)/2
    a = 1/b-1/(1-b)
    if not selected and p>a:
        return R/2+(p-a)/(1/b**2+1/(1-b)**2)
    return .5*(p/(2+hypot(2,p)))


def trial(h,prefix,delta=DELTA,visit=None,alpha=1.):
    u = delta/(16*(h+1)**2)
    count = 1024*(h+1)**3/(delta**2)

    def shoot(tail):
        p = flow = tail
        moved = 0
        for j in range(h,0,-1):
            d = drain(p,j<=prefix)
            if d>=DROP and not moved:
                moved = j
            flow += alpha*d
            p += flow
        t = flow/(alpha*count*u)
        # Difference of derivatives without subtraction of close values.
        if t>=1/4:
            return float('inf'),p,t,moved
        residual = t/(.25*(.25-t))+t/(.75*(.75+t))+u*p-delta*8/3
        return residual,p,t,moved

    lo,hi = 0.,64.*(h+1)**2
    for _ in range(h+100):
        mid = (lo+hi)/2
        if mid==lo or mid==hi:
            break
        if shoot(mid)[0]>0:
            hi = mid
        else:
            lo = mid
    residual,p,t,moved = shoot(lo)
    assert abs(residual)<1e-12 and p<43*(h+1)**2 and 0<t<delta/2
    if visit is not None:
        p = flow = lo
        record = []
        for j in range(h,0,-1):
            d = drain(p,j<=prefix)
            if j>prefix:
                record.append((j,p,d))
            flow += alpha*d
            p += flow
        visit(prefix,moved,record)
    return moved,lo


def run(h,delta=DELTA,visit=None):
    prefix = calls = largest = 0
    while True:
        new,tail = trial(h,prefix,delta,visit)
        calls += 1
        if new==prefix:
            assert prefix==h and tail>1
            return calls,largest
        assert prefix<new<=h
        largest = max(largest,new-prefix)
        prefix = new


if __name__=='__main__':
    for h in (32,64,128,256,512,1024):
        print('length, trials, maximum new drains',h,*run(h))
