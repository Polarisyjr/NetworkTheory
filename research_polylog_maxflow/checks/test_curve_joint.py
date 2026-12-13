"""Exact tests for fixed projection steps and prefix reaggregation."""
from fractions import Fraction as F
from random import Random
from curve_joint import History
from curve_grid import cube
from random_curve import lift,projection
from deficit import div


def test(L,seed):
    rng = Random(seed)
    n,raw = cube(L,seed,True)
    edges,c = lift(raw,0,1)
    m = len(edges)
    s = [F(2)**rng.randint(-3,3) for _ in edges]
    def proj(x):
        y = projection(n,edges,[k*k for k in s],
                       [k*x.get(i,0) for i,k in enumerate(s)])
        return {i:a*k for i,(a,k) in enumerate(zip(y,s)) if a}
    def inner(x,y):
        return sum(a*y.get(i,0) for i,a in x.items())
    def dot(A,B):
        return sum(a*b for a,b in zip(A,B))
    for _ in range(16):
        z = [F(rng.randrange(-8,9),8) for _ in edges]
        r = [F(2)**rng.randint(-4,4) for _ in edges]
        a = [v*t for v,t in zip(z,r)]
        b = [v/t for v,t in zip(z,r)]
        w = [u+v for u,v in zip(a,b)]
        x = dict(enumerate(w))
        q = proj(x)
        y = [q.get(i,0) for i in range(m)]
        d = [v-u for u,v in zip(y,w)]
        assert dot(y,d)==0
        assert dot(a,y)+dot(b,d)>=dot(z,z)
    grid = F(1,2**14)
    def read(x):
        return {i:round(v/grid)*grid for i,v in proj(x).items() if abs(v)>grid/2}
    hist = History(read)
    exact = {}
    for j in range(1,66):
        i = rng.randrange(5) if j%3 else rng.randrange(m)
        a = F(rng.choice((-1,1)),16)
        exact[i] = exact.get(i,0)+a
        touched = hist.add(i,a)
        assert i in touched
        y = proj(exact)
        assert not any(div(n,edges,[y.get(k,0)/s[k] for k in range(m)]))
        assert inner(exact,y)==inner(y,y)
        for k in range(m):
            assert abs(hist.flow.get(k,0)-y.get(k,0))<=len(hist.blocks)*grid/2
            assert hist.flow.get(k,0)-hist.dual.get(k,0)==exact.get(k,0)
    assert hist.cost<=65*7*(1+hist.peak**2)
    print('side arcs local_inequalities prefix_tests peak_input',L,m,16,65,hist.peak)


if __name__=='__main__':
    test(3,126)
    test(4,127)
    # Uncompensated joint steps can point uphill.
    edges = [(0,1,1)]*2
    q = projection(2,edges,[F(1),F(1)],[F(1),F(4)])
    assert q==[F(-3,2),F(3,2)]
    naive = sum(z*(r*a+(z-a)/r) for z,r,a in zip([1,4],[16,1],q))
    assert naive==F(-251,32)
    print('uncompensated derivative score',naive)
