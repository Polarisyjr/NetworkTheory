"""Binary64 diagnostic. Process the bundled three-vertex example up to 3/25.
All k fast coordinates share one gradient, so their breakpoints can be merged.
"""
from random import Random
from random_curve import parameters


def events(rng,u,B,P,levels):
    # Each list is in decreasing gradient order; only lower-side bands.
    H = 1/u**2
    z = u/2
    grad = 0.
    for level in range(3,levels+1):
        base = 1<<(150*P-level)
        w = u/2**level
        knots = [w*(1+rng.getrandbits(150*P-level)/base)
                 for _ in range(B) if rng.getrandbits(3)]
        assert len(knots)>=B//2
        if level==3:
            assert sum(r>.21*u for r in knots)>=B/64
        for r in sorted(knots,reverse=True):
            grad += H*(r-z)
            new = H+1/(B*w*w)
            yield grad,1/new-1/H
            H,z = new,r


def run(k):
    rng = Random(350)
    U = 4*k+1
    P,K,T = parameters(U,U)
    B = 16*P
    # M fast auxiliaries, L original and auxiliary, R return and its auxiliary.
    # A single terminal potential difference determines each class gradient.
    rows = [sorted((item for _ in range(k) for item in events(rng,1,B,P,3)),
                   reverse=True)]
    for u in (1,1,U,U):
        rows.append(list(events(rng,u,B,P,30)))
    orient = (1,1,-1,1,-1)
    fee = (2,0,2,-1,2)
    groups = (0,1,1,2,2)
    a = [float(k),1.,1.,float(U*U),float(U*U)]
    x = [k/2,.5,.5,U/2,U/2]
    p = [0.]*3
    idx = [0]*5
    now = 0.
    max_error = largest = 0.
    while True:
        g = [7*k+a[0],a[1]+a[2],a[3]+a[4]]
        offset = [(2*a[0]-6*k)/g[0],-2*a[2]/g[1],(-a[3]-2*a[4])/g[2]]
        z = -sum(offset)/sum(1/w for w in g)
        mu = [r+z/w for r,w in zip(offset,g)]
        if not now:
            start = mu[0]
        if now==.12:
            break
        slope = [d*mu[b]-c for d,c,b in zip(orient,fee,groups)]
        grad = [d*p[b]-now*c for d,c,b in zip(orient,fee,groups)]
        # Only L original can have positive gradient here; guard against
        # both upper-band hits and recrossings on every affine interval.
        best,hit = .12-now,None
        for i,s in enumerate(slope):
            if s<0 and idx[i]<len(rows[i]):
                dt = (rows[i][idx[i]][0]-grad[i])/s
                if dt<best:
                    best,hit = dt,i
        assert best>0
        now = .12 if hit is None else now+best
        p = [r+best*v for r,v in zip(p,mu)]
        for i,s in enumerate(slope):
            x[i] += best*a[i]*s
            if i:
                u = 1 if i<3 else U
                assert u*2**-30<x[i]<u/4*3
            if idx[i] and s>0:
                assert grad[i]+best*s<rows[i][idx[i]-1][0]
        # Passive M coordinates have unit curvature throughout.
        f = (x[0]+3*k*(.5+p[0])-k*(.5-p[0])-3*k*(.5-p[0]-2*now))
        max_error = max(max_error,abs(f-(x[1]-x[2])),abs(f-(x[3]-x[4])),abs(sum(p)))
        assert max_error<1e-7
        if hit is not None:
            old = mu[0]
            a[hit] += rows[hit][idx[hit]][1]
            idx[hit] += 1
            assert a[hit]>0
            # Re-evaluate the common potential after exactly one update.
            g = [7*k+a[0],a[1]+a[2],a[3]+a[4]]
            b = [(2*a[0]-6*k)/g[0],-2*a[2]/g[1],(-a[3]-2*a[4])/g[2]]
            new = b[0]-sum(b)/sum(1/w for w in g)/g[0]
            largest = max(largest,abs(old-new))
    assert a[0]<=5*k/6 and start-mu[0]>1/30
    print('k, events, max single speed change, total change',
          k,sum(idx),format(largest,'.5g'),round(start-mu[0],6))


if __name__=='__main__':
    run(256)
    run(512)
