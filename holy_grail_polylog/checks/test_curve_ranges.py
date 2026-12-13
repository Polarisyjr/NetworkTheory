"""Rational reference for stale gap weights and sparse two-endpoint loads.
A range query is implemented by direct summation. Dense checks are audits.
"""
from random import Random
from fractions import Fraction as Q
from random_curve import projection


def instance(rng):
    n = 3
    h = [(i,(i+1)%n,1) for i in range(n)]*2
    N = len(h)
    c = [Q(rng.choice((-1,1))*rng.randrange(1,6),5) for _ in h]
    signs = [rng.choice((-1,1)) for _ in h]
    r = [Q(1,2)+d*Q(rng.randint(8001,19000),100003) for d in signs]
    # Avoid degeneracy, and use a different curvature at each hinge.
    w = [Q(1+i,9) for i in range(N)]
    end = Q(1,4)
    depth = 16
    tol = Q(1,128)
    radius = Q(1,8)
    cache = {}
    def data(mask):
        if mask not in cache:
            H = [1+a*b for a,b in zip(w,mask)]
            b = [Q(1,2)+u*a*z for u,a,z in zip(w,mask,r)]
            y = projection(n,h,H,b)
            v = projection(n,h,H,[-a for a in c])
            cache[mask] = H,b,y,v
        return cache[mask]

    def point(mask,t):
        H,b,y,v = data(mask)
        return [u+t*z for u,z in zip(y,v)]

    def audit(mask,t):
        x = point(mask,t)
        assert all(z!=a and ((z-a)*d>0)==j for z,a,d,j in zip(x,r,signs,mask))
        return x

    stats = [0]*8
    weights = [abs(z-Q(1,2)) for z in r]

    def visit(left,right,level,mask):
        stats[0] += 1
        start = audit(mask,left)
        old = weights[:]
        assert all(a/2<=abs(y-z)<=2*a for a,y,z in zip(old,start,r))
        H,b,y,v = data(mask)
        dt = right-left
        touched = set()
        target = mask
        if level==depth:
            # In this toy family ||v||_infty <= N, for every status vector.
            possible = [i for i,a in enumerate(weights) if a<=2*N*dt]
            assert len(possible)<=1
            if possible:
                i = possible[0]
                trial = point(mask,right)[i]
                if ((trial-r[i])*signs[i]>0)!=mask[i]:
                    new = list(mask)
                    new[i] = not new[i]
                    target = tuple(new)
                    stats[2] += 1
                touched.add(i)
        elif sum((dt*z/a)**2 for z,a in zip(v,weights))>radius**2:
            stats[1] += 1
            mid = (left+right)/2
            first,t1 = visit(left,mid,level+1,mask)
            target,t2 = visit(mid,right,level+1,first)
            touched = t1|t2
        stop = audit(target,right)
        # Child changes can be ignored on untouched rows only.
        assert all(old[i]==weights[i] for i in range(N) if i not in touched)
        H1,b1,_,_ = data(target)
        changed = [i for i in range(N) if mask[i]!=target[i]]
        load = [-dt*z for z in c]
        for i in changed:
            load[i] += b1[i]-b[i]-(H1[i]-H[i])*start[i]
        diff = projection(n,h,H1,load)
        assert all(z==b-a for z,a,b in zip(diff,start,stop))
        stats[3] += len(changed)
        cost = [(z/a)**2 if i not in touched else 0 for i,(z,a) in enumerate(zip(diff,old))]
        def recover(lo,hi):
            stats[4] += 1
            if sum(cost[lo:hi])<=tol**2:
                return
            if hi==lo+1:
                assert lo not in touched
                touched.add(lo)
                stats[5] += 1
                return
            mid = (lo+hi)//2
            recover(lo,mid)
            recover(mid,hi)
        recover(0,N)
        stats[6] += len(touched)
        for i in touched:
            weights[i] = abs(stop[i]-r[i])
        for i in range(N):
            if i not in touched:
                stats[7] += int(old[i]!=abs(stop[i]-r[i]))
                assert abs(diff[i])<=tol*old[i] and old[i]==weights[i]
            assert weights[i]/2<=abs(stop[i]-r[i])<=2*weights[i]
        return target,touched
    visit(Q(0),end,0,(False,)*N)
    return stats


if __name__=='__main__':
    rng = Random(3677993)
    runs = [instance(rng) for i in range(16)]
    print('windows splits switches changed loads queries new refreshes writes stale')
    print(*(sum(col) for col in zip(*runs)))
