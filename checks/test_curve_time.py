"""Rational checks of a single projected submatrix across multiple restarts."""
from random import Random
from fractions import Fraction as Q
from random_curve import projection
from test_curve_locality import inverse_column


def one(rng):
    n = rng.randrange(2,6)
    edges = [(i,(i+1)%n,1) for i in range(n)]
    edges += [(*rng.sample(range(n),2),1) for _ in range(4)]
    m = len(edges)
    H = [Q(rng.randrange(3,20)) for _ in edges]
    c = [Q(rng.randrange(-3,4)) for _ in edges]
    v0 = projection(n,edges,H,c)
    M = [projection(n,edges,H,[Q(i==j) for i in range(m)]) for j in range(m)]
    assert M==list(map(list,zip(*M)))
    S = rng.sample(range(m),rng.randrange(1,m))
    F = H[:]
    samples = []
    seen = set()
    for j in range(1,10):
        if j%3==0 and len(S)<m:
            S.append(rng.choice(sorted(set(range(m))-set(S))))
        i = rng.choice(S)
        F[i] = H[i]*rng.choice((Q(1,8),Q(1,2),Q(2),Q(9)))
        seen.add(F[i]>H[i])
        block = [[int(i==k)+M[i][k]*(F[k]-H[k]) for k in S] for i in S]
        local = inverse_column(block,[v0[k] for k in S])
        v = projection(n,edges,F,c)
        assert local==[v[k] for k in S]
        unit = rng.choice(S)
        response = projection(n,edges,F,[Q(i==unit) for i in range(m)])
        assert inverse_column(block,[M[i][unit] for i in S])==[response[i] for i in S]
        dt = Q(rng.randrange(1,11),16)
        offset = [Q(0)]*m
        for i,w in zip(S,local):
            offset[i] = -dt*(F[i]-H[i])*w
        samples.append((dt,offset,[dt*a for a in v]))
    for j in (1,4,9):
        weights = [Q(rng.randint(-7,7),rng.randint(1,9)) for _ in range(j)]
        rhs = [sum(w*(c[i]*t+h[i]) for w,(t,h,p) in zip(weights,samples)) for i in range(m)]
        exact = [sum(w*p[i] for w,(t,h,p) in zip(weights,samples)) for i in range(m)]
        assert projection(n,edges,H,rhs)==exact
    return len(seen)==2


def bracket(rng):
    n = rng.randint(1,8)
    gaps = [Q(rng.randint(1,9)) for _ in range(n)]
    prev = [Q(rng.randint(0,39),320) for _ in gaps]
    step = [Q(rng.randint(1,24),16)/a for a in gaps]
    a = [t*rng.randint(1,4) for t in prev]
    b = [(x+y)*rng.randint(1,4) for x,y in zip(prev,step)]
    assert max(a)<Q(1,2)
    if max(b)<Q(1,2):
        return 0
    theta = Q(0) if max(a)>=Q(1,8) else min((Q(1,8)-x)/y for x,y in zip(a,step))
    upper = [x+theta*y for x,y in zip(a,step)]
    exact = [x+theta*y for x,y in zip(prev,step)]
    assert 0<=theta<=1 and max(exact)<Q(1,2) and max(upper)>=Q(1,8)
    promoted = [x for x,y in zip(exact,upper) if y>=Q(1,16)]
    assert promoted and min(promoted)>=Q(1,64)
    return 1


if __name__=='__main__':
    rng = Random(18076)
    print('nine updates, mixed signs, three aggregate solves',80,sum(one(rng) for _ in range(80)))
    print('prefix brackets, failed endpoints',2000,sum(bracket(rng) for _ in range(2000)))
