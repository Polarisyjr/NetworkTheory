"""Exact matrix tests of the translated voltage certificate, spectral gap,
power-weighted variance and a weakly grounded comparison."""
from fractions import Fraction as F
from random import Random
from test_barrier_reduce import grad,hess,plusdiag,solve
from test_barrier_voltage import pd,dot


def combine(A,B,scale):
    return [[x+scale*y for x,y in zip(row,other)] for row,other in zip(A,B)]


def variance(weights):
    total = sum(weights)
    return [[(x if i==j else 0)-x*y/total for j,y in enumerate(weights)]
            for i,x in enumerate(weights)]


def weighted(rng):
    k = 12
    n = 6
    lengths = [F(i,7) for i in (1,1,5,13)]*3
    rng.shuffle(lengths)
    assert sum(x*x for x in lengths)==k
    edges = [(i,(i+1)%n) for i in range(n)]+[rng.sample(range(n),2) for _ in range(k-n)]
    # The vertex n is ground. All vectors of masses below have zero mass there.
    y = F(3,7)
    scale = F(35,12)
    assert hess(y)==scale**2
    b = F(1,2**24)
    mu = F(1,4)
    s = 32*b
    assert s*s*mu==(16*b)**2
    capacities = [t*scale for t in lengths]
    anchors = [y+b*F(rng.randint(-20,20),100) for _ in lengths]
    flows = [c*(y-a) for c,a in zip(capacities,anchors)]
    masses = [F() for _ in range(n)]
    power = masses.copy()
    d = masses.copy()
    for (i,j),t,g,a in zip(edges,lengths,flows,anchors):
        assert (grad(y)-grad(a))**2<=b*b*hess(a)
        assert abs(g)<=2*b*t
        d[i] += g
        d[j] -= g
        w = s*t*t/(1+s*t)
        for v in (i,j):
            masses[v] += 1+t
            power[v] += g*g/w
    assert sum(d)==0
    L = plusdiag([[F()]*n for _ in range(n)],[m/2 for m in masses])
    def lap(alpha):
        A = [row.copy() for row in L]
        for (i,j),t in zip(edges,lengths):
            w = t*t/(1+alpha*t)
            A[i][i] += w
            A[j][j] += w
            A[i][j] -= w
            A[j][i] -= w
        return A
    assert pd(combine(lap(1),variance(masses),-mu))
    K = [[s*x for x in row] for row in lap(s)]
    H = sum(power)
    assert 0<H<=16*k*b*b/s and pd(combine(K,variance(power),-64))
    pi = [h/H for h in power]
    # Expand the centered signed diagonal on the grounded subspace.
    D = [[(x if i==j else 0)-x*pi[j]-z*pi[i] for j,z in enumerate(d)]
         for i,x in enumerate(d)]
    assert all(pd(combine(K,D,sign*4)) for sign in (1,-1))
    energy = dot(d,solve(K,d))
    assert energy<=H/2
    for (i,j),t in zip(edges,lengths):
        unit = [F(int(v==i)-int(v==j)) for v in range(n)]
        assert 0<dot(unit,solve(K,unit))<=(1+s*t)/(s*t*t)
    return k


def pair_cloud():
    # Complete bipartite graph with a linear copy on the same support.
    # Work with the exact aggregates of either side and one distinguished
    # grounded vertex. The other side is symmetric under reversing the sign.
    for size in [2**i for i in (10,12,14,16)]:
        n = size**2
        t = F(1,size)
        s = F(1,32)
        g = s/128
        w = s+s/(1+s)
        # Set 0 at one positive vertex, 1+t on remaining positive vertices,
        # and 1-t on every negative vertex.
        signed = n*g*((n-1)*(1+t)**2-n*(1-t)**2)
        norm = w*(n*(1-t)**2+n*(n-1)*(2*t)**2)
        assert signed>norm
        # For uniform centering the Poincare bound is 1/(n*w).
        energy = n*n*g*g/w
        nu = 1/(2*n*n*w)
        assert (1-g/w)**2>4*energy*nu


def path():
    for n in (8,64,512,4096):
        v = [F(i,n) for i in range(n+1)]
        left = [max(F(0),1-4*x) for x in v]
        right = left[::-1]
        tests = [[int(i==j) for i in range(n+1)] for j in (0,n//4,n//2,n)]
        tests += [[1]*(n+1),[1]+[0]*(n-1)+[1]]
        for weights in tests:
            pi = [F(x,sum(weights)) for x in weights]
            if min(dot(pi,left),dot(pi,right))<=F(1,4):
                a = min((left,right),key=lambda x:dot(pi,x))
                m = dot(pi,a)
                assert abs((a[0]-m)**2-(a[-1]-m)**2)>=F(1,2)
                assert sum((x-y)**2 for x,y in zip(a,a[1:]))==F(4,n)
            else:
                mean = dot(pi,v)
                assert sum(p*(x-mean)**2 for p,x in zip(pi,v))>=F(1,64)


if __name__=='__main__':
    rng = Random(7024)
    print('weighted systems, arc checks',100,sum(weighted(rng) for _ in range(100)))
    pair_cloud()
    path()
    print('grounding separations, path centers',4,24)
