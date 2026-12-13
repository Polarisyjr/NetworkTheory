"""Exact rank-one, value-gain and conditional drift tests for quadratic anchors."""
from fractions import Fraction as F
from random import Random
from random_curve import projection, lift


def coeff(a,u,k):
    H = (1-k)*(1/a**2+1/(u-a)**2)
    grad = 1/(u-a)-1/a
    return H,grad


def lower(w):
    # Third-order Taylor lower bound on -log(1+w), valid on (-1,infty).
    assert w>-1
    return -w+w*w/2-w**3/3


def upper(x):
    den = 1<<2048
    return F(-((-x.numerator*den)//x.denominator),den)


def run(rng,p):
    k = F(1,128*p)
    r = k/128
    n = 3
    arcs = [(0,1,2),(1,2,3),(0,2,2),(1,0,1)]
    h,c = lift(arcs,0,2)
    N = len(h)
    u = [F(w) for s,t,w in h]
    # Vary anchors independently of the circulation constraint.
    a = [w*(F(1,2)+r*rng.randint(-5,5)/16) for w in u]
    time = r*rng.randint(1,6)/24
    H,g = map(list,zip(*(coeff(x,w,k) for x,w in zip(a,u))))
    load = [f*x-j-time*t for f,x,j,t in zip(H,a,g,c)]
    y = projection(n,h,H,load)

    def sq(y,a,H):
        return [f*(x-b)**2 for x,b,f in zip(y,a,H)]

    z2 = sq(y,a,H)
    if not r*r/4<=max(z2)<=(4*r)**2:
        return 0,0
    W = -sum(upper(-z**(p//2)) for z in z2)
    A = sum(upper(z**(p-1)) for z in z2)
    drift = F(0)
    selected = 0
    for i,s in enumerate(z2):
        if s<(r/8)**2:
            continue
        d = y[i]-a[i]
        best = None
        col = projection(n,h,H,[F(j==i) for j in range(N)])
        for m in (-1,1):
            # Relative anchor perturbation, at most r/128 in local units.
            b = y[i]+m*d/512
            J,l = coeff(b,u[i],k)
            change = J-H[i]
            diff = y[i]-b
            force = l+J*diff-g[i]-H[i]*d
            denom = 1+change*col[i]
            predicted = [x-v*force/denom for x,v in zip(y,col)]
            H1,a1,h1 = H[:],a[:],load[:]
            H1[i],a1[i],h1[i] = J,b,J*b-l-time*c[i]
            fresh = projection(n,h,H1,h1)
            assert predicted==fresh
            gain = (lower((b-a[i])/a[i])+lower((a[i]-b)/(u[i]-a[i]))
                    +l*diff+J*diff**2/2-g[i]*d-H[i]*d**2/2
                    -force**2*col[i]/(2*denom))
            assert gain>=k*s/8
            new = sq(fresh,a1,H1)
            assert new[i]<=s/64
            delta = sum(upper(z**(p//2)) for z in new)-W
            if best is None or delta>best:
                best = delta
        # Worst of the two errors and either extreme sampling weight.
        factor = 2 if best>0 else F(1,2) if s>=(r/4)**2 else 0
        drift += upper(factor*s**(p//2-1)*best)
        selected += 1
    assert drift<=-A/4
    return 1,selected


if __name__ == '__main__':
    rng = Random(928)
    for p in (8,16):
        states,rows = map(sum,zip(*(run(rng,p) for _ in range(12))))
        assert states>=6 and rows>=states
        print('power states rows signed_resets',p,states,rows,2*rows)
