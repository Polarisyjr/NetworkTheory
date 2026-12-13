"""Primal screening, signed elimination, and the block obstruction."""
from math import sqrt
from random import Random
from test_barrier_reduce import grad, hess, solve, plusdiag, mv
from test_barrier_screen import screen
from test_barrier_lift import edge


def signed_case(rng):
    n = rng.randrange(4, 14)
    size = rng.randrange(1, n)
    g = [rng.randrange(0, 3) for _ in range(n)]
    k = plusdiag([[0.]*n for _ in range(n)], g)
    lift = plusdiag([[0.]*(2*n) for _ in range(2*n)], g*2)
    for _ in range(n*4):
        i, j = rng.sample(range(n), 2)
        w = rng.uniform(.2, 1.5)*rng.choice([-1, 1])
        edge(k, i, j, w)
        edge(lift, i, j+n*(w < 0), abs(w))
        edge(lift, i+n, j+n*(w > 0), abs(w))
    a = [rng.uniform(.04, .96) for _ in range(n)]
    scale = [rng.uniform(.1, 4.) for _ in a]
    d = [hess(x)*s*s if i>=size else 0. for i, (x, s) in enumerate(zip(a, scale))]

    def eliminate(matrix, keep):
        elim = sorted(set(range(len(matrix)))-set(keep))
        block = [[matrix[i][j] for j in elim] for i in elim]
        columns = []
        for j in keep:
            inv = solve(block, [matrix[i][j] for i in elim])
            columns.append([matrix[i][j]-sum(matrix[i][t]*v for t, v in zip(elim, inv))
                            for i in keep])
        return columns

    small = eliminate(plusdiag(k, d), range(size))
    two = eliminate(plusdiag(lift, d*2), [*range(size), *range(n, n+size)])
    for i, row in enumerate(small):
        assert 2*row[i]+1e-10 >= sum(map(abs, row))
        for j, x in enumerate(row):
            assert abs(x-two[i][j]+two[i][j+size]) < 1e-10

    # Normalize the stationary point and compare to its absolute-value system.
    s = [sqrt(hess(x)) for x in a]
    r = [[w/(s[i]*scale[i]*s[j]*scale[j]) for j,w in enumerate(row)]
         for i,row in enumerate(k)]
    y = [rng.uniform(.001, .999) for _ in a]
    u = [(z-x)*v for x,z,v in zip(a,y,s)]
    v = [(grad(z)-grad(x))/t for x,z,t in zip(a,y,s)]
    e = [x+w for x,w in zip(mv(r,u),v)]
    m = [[w if i==j else -abs(w) for j,w in enumerate(row)] for i,row in enumerate(r)]
    for t, z, b in zip(map(abs,u), mv(m,list(map(abs,u))), e):
        assert z+t/(1+t) <= abs(b)+1e-11


def path(h):
    n = h+1
    delta = 2**-24
    cap = 1024*n*n
    u = delta/(16*n*n)
    count = 1024*n**3*2**48
    tau = 1/(16*(count+h+1))
    # K is a unit path from 1 to ground, with count leaves at vertex 1.
    # Each leaf has conductance u^2. Q = diag(1/u,cap,...) K diag(1/u,cap,...).
    def shoot(tail):
        p = current = tail
        chain = []
        for j in range(h,0,-1):
            if p >= cap-1:
                return float("inf"), None
            chain.append(p)
            current += (delta*(1-1/(cap-1))+p/(1+p)+p/((cap-1)*(cap-1-p)))
            if j != 1:
                p += current
        v = u*p+current/(count*u)
        err = v*(1/(.25*(.25-v))+1/(.75*(.75+v)))+current/(count*u)-8*delta/3
        return err, [v]+chain[::-1]

    lo, hi = 0., float(cap-1)
    assert shoot(lo)[0]<0
    for _ in range(100):
        mid = (lo+hi)/2
        if shoot(mid)[0]>0:
            hi = mid
        else:
            lo = mid
    err, values = shoot(lo)
    assert abs(err)<delta*1e-10 and min(values[1:])>1 and 0<values[0]<delta/3
    source, load = u*sqrt(hess(.75)), sqrt(hess(1/cap))/cap
    truth = [values[0]*sqrt(hess(.75))]+[x*load for x in values[1:]]
    rows = [(0,source,count)]+[(i,load,1) for i in range(1,n)]
    weights = [count*u*u]+[1.]*h

    def linear(d,rhs):
        # Symmetric leaves stay identical throughout the auxiliary iteration.
        diag = [weights[0]+tau*count*source**2+d[0]]
        diag += [weights[i-1]+weights[i]+tau*load**2+d[i] for i in range(1,n)]
        z = rhs.copy()
        for j in range(1,n):
            c = weights[j-1]/diag[j-1]
            diag[j] -= c*weights[j-1]
            z[j] += c*z[j-1]
        z[-1] /= diag[-1]
        for j in range(h-1,-1,-1):
            z[j] = (z[j]+weights[j]*z[j+1])/diag[j]
        return z

    # A priori box bound for the normalized coordinates.
    marked, rounds = screen(n,linear,rows,delta,2*cap,truth)
    assert marked == set(range(1,n))
    print(h, rounds, len(marked), int(truth[-1]))


def ladder(h):
    edges = [(i,i+1) for i in range(h)]+[(i,i+1) for i in range(h+1,2*h+1)]
    edges += [(i,i+h+1) for i in range(h+1)]
    cycles = [{i:1,h+i:-1,2*h+i:-1,2*h+i+1:1} for i in range(h)]
    for cycle in cycles:
        for mask in range(1,16):
            div = [0]*(2*h+2)
            for j,(i,v) in enumerate(cycle.items()):
                if mask >> j & 1:
                    a,b = edges[i]
                    div[a] += v
                    div[b] -= v
            assert (not any(div)) == (mask == 15)
            assert mask==15 or sum(x*x for x in div)>=2
    for x,y in zip(cycles,cycles[1:]):
        e, = set(x)&set(y)
        for j in range(len(edges)):
            if j != e:
                assert not x.get(j,0) or not y.get(j,0)


if __name__ == "__main__":
    rng = Random(1877)
    for _ in range(100):
        signed_case(rng)
    ladder(48)
    print("signed eliminations 100, ladder squares 48")
    print("h active_scales selected floor_tail")
    for h in (16,64,256,1024):
        path(h)
