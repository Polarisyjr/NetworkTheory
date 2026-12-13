"""Rational one-step tests on terminal-face grid subgraphs and compressed bases."""
from fractions import Fraction as F
from random import Random

from curve_grid import cube
from deficit import div
from random_curve import lift


def fork(d):
    # Vertex 0 and 1 represent the x=0 and x=d faces.
    arcs = [(0, 2, 1)]
    for y in (0, 2):
        last = 2
        for x in range(1, d+1):
            target = len(arcs)+2 if x < d else 1
            arcs.append((last, target, 1))
            last = target
    n = 1+max(max(i,j) for i,j,w in arcs)
    return n, arcs


def groups(d):
    n, arcs = fork(d)
    a, c = lift(arcs, 0, 1)
    sizes = [1, 2*d, 1]*2
    def expand(z):
        return [x for x,m in zip(z,sizes) for _ in range(m)]
    cycles = [[int(i%3==j) for i in range(6)] for j in range(3)]
    cycles.append([2,1,2,0,0,0])
    cuts = [[1,0,-1,-1,0,1],[0,1,-d,0,-1,d]]
    for z in cycles:
        assert not any(div(n,a,expand(z)))
    for z in cuts:
        pi = {0:0}
        for (s,t,w),h in zip(a,expand(z)):
            assert pi.setdefault(t,pi[s]-h)==pi[s]-h
    # Check the weighted orthogonal decomposition at varying positive H.
    H = [F(i*i+1,3) for i in range(6)]
    def dot(x,y):
        return sum(m*u*v*h for m,u,v,h in zip(sizes,x,y,H))
    basis = []
    for row in cycles+[[x/h for x,h in zip(z,H)] for z in cuts]:
        row = list(map(F,row))
        for z in basis:
            a = dot(row,z)/dot(z,z)
            row = [x-a*y for x,y in zip(row,z)]
        assert dot(row,row)>0
        basis.append(row)
    for i in range(6):
        e = [F(j==i) for j in range(6)]
        assert sum(dot(e,z)**2/dot(z,z) for z in basis)==dot(e,e)
    return len(arcs)


def check(seed):
    rng = Random(seed)
    n,g = cube(3,seed,True)
    arcs,c = lift(g,0,1)
    u = [F(w) for s,t,w in arcs]
    def cycle():
        a = [rng.randint(-2,2) for _ in g]+[0]
        # Add a signed circulation along one path from 0 to 1.
        reach = {0:[]}
        for _ in range(n):
            for i,(s,t,w) in enumerate(g):
                if s in reach and t not in reach:
                    reach[t] = reach[s]+[(i,1)]
                if t in reach and s not in reach:
                    reach[s] = reach[t]+[(i,-1)]
        q = a+a
        for i,sign in reach[1]+[(len(g),1)]:
            q[i] += sign
        assert not any(div(n,arcs,q))
        return q
    def gradient():
        pi = [rng.randint(-3,3) for _ in range(n)]
        return [pi[s]-pi[t] for s,t,w in arcs]
    y = [w/2+F(z,2**17) for z,w in zip(cycle(),u)]
    g0 = [F(z,2**18)-F(b,2**16) for z,b in zip(gradient(),c)]
    q = [F(z,16) for z in cycle()]
    h = [F(z,16*len(g)) for z in gradient()]
    p = 12
    G = m = W = 0
    S = []
    for i,(a,b,w,x,t) in enumerate(zip(y,g0,u,q,h)):
        if x==t==0:
            continue
        S.append(i)
        H = 1/a**2+1/(w-a)**2
        third = 2/(w-a)**3-2/a**3
        gap = b+1/a-1/(w-a)
        r2 = gap**2/H
        assert r2<F(3,1024)**2 and x*x*H<=1 and t*t<=H
        weight = r2**(p//2-1)
        m += weight
        G += weight*gap/H*(t+H*x+gap*third*x/(2*H))
        W += weight*r2
    assert m and G
    step = -G/(1024*p*m)
    new = 0
    for i in S:
        a,b,w = y[i]-step*q[i],g0[i]+step*h[i],u[i]
        assert 0<a<w
        term = ((b+1/a-1/(w-a))**2/(1/a**2+1/(w-a)**2))**(p//2)
        # A dyadic upper bound avoids multiplying all post-step denominators.
        new += F(-((-term.numerator << 512)//term.denominator),1<<512)
    assert W-new>=G**2/(2048*m)
    return len(S)


if __name__=='__main__':
    print('fork arcs',*[groups(d) for d in (8,31,128,512)])
    print('mixed grid actions rows',sum(check(i) for i in range(10)))
