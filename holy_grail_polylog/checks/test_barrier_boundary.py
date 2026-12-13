"""Exact packing of boundary flux in two cubes and scalar true-tail checks."""
from fractions import Fraction as F
from itertools import permutations,product
from random import Random
from test_barrier_reduce import grad,hess
from test_barrier_voltage import dot

R = F(1,64)


def diffuse(L,corner):
    # Average the six coordinate orders. Store 6*L^3 times each edge flow.
    currents = {}
    scale = 6*L**3
    h = 1
    while h<L:
        for order in permutations(range(3)):
            dims = [h]*3
            for axis in order:
                dims[axis] *= 2
                load = L**3//(dims[0]*dims[1]*dims[2])
                for v in product(*(range(d) for d in dims)):
                    if v[axis]==2*h-1:
                        continue
                    u = list(v)
                    u[axis] += 1
                    a,b = [tuple(L-1-x if c else x for c,x in zip(corner,z))
                           for z in (v,u)]
                    sign = 1 if a<b else -1
                    edge = (a,b) if sign==1 else (b,a)
                    currents[edge] = currents.get(edge,0)+sign*load*min(u[axis],2*h-u[axis])
        h *= 2
    div = {}
    for (a,b),v in currents.items():
        div[a] = div.get(a,0)+v
        div[b] = div.get(b,0)-v
    assert len(div)==L**3
    assert all(t==(scale if v==tuple(c*(L-1) for c in corner) else 0)-6
               for v,t in div.items())
    assert sum(t*t for t in currents.values())<=144*scale**2
    return currents


def pair(L):
    a = diffuse(L,(0,0,0))
    b = diffuse(L,(1,0,0))
    scale = 6*L**3
    load = max(abs(a.get(e,0))+abs(b.get(e,0)) for e in a.keys()|b.keys())
    assert 2*load<scale
    assert F(3,4)*F(load,scale)<F(9,10)*F(63,64)*F(7,16)
    return str(F(load,scale))


def scalar(rng):
    a = F(rng.randint(1,99),100)
    s = min(a,1-a)
    width = R*s
    x = a+F(rng.randint(-7000,7000),1000)*width
    y = F(rng.randint(1,999),1000)
    # Compare the extension at x and the true law at y. All quantities
    # use the squared normalization, so no square roots are needed.
    boundary = min(max(x,a-width),a+width)
    gx = grad(boundary)+hess(boundary)*(x-boundary)
    D = hess(a)
    Y2 = (D*(y-a)+grad(y)-grad(a))**2/D
    gain = -4*(y-x)*(grad(y)-gx)
    assert gain<=2*Y2
    if abs(y-a)<F(15,16)*width:
        assert gain<=0
        return 0
    if abs(x-a)<=F(7,8)*width:
        margin = -gain*512/R**2-1
        assert margin>0 and margin**2>=Y2
        return 1
    return 0


def compare(rng):
    # Manufacture a KKT system in one patch by backsolving its injection.
    # Ground shunts are nonuniform. Include one linear internal edge.
    m = 5
    eta = [F(i+1,8) for i in range(m+1)]
    center = [F(rng.randint(15,85),100) for i in range(m)]
    x = [v+F(rng.randint(-8,8),1000) for v in center]
    t = [F()]
    for old,new in zip(center,x):
        t.append(t[-1]+grad(new)-grad(old))
    shift = dot(t,eta)/sum(eta)
    t = [v-shift for v in t]
    z = [b-a for a,b in zip(center,x)]
    v = [grad(b)-grad(a) for a,b in zip(center,x)]
    g = t[0]-t[-1]
    f = [sum(a*b for a,b in zip(t[:i+1],eta))-z[i] for i in range(m)]
    sigma = [min(y,1-y) for y in center]
    ratios = [a/b for a,b in zip(f,sigma)]
    energy = sum(a*b*b for a,b in zip(eta,t))+g*g+dot(z,v)
    assert energy==-dot(f,v)+g*g
    if max(map(abs,ratios))<=F(3,4):
        assert energy<=36*(dot(ratios,ratios)+g*g)*4**4
        return 1
    return 0


if __name__=='__main__':
    print('two corners, maximum combined load',[(n,pair(n)) for n in (8,16,32)])
    rng = Random(90541)
    missed = sum(scalar(rng) for _ in range(4000))
    feasible = sum(compare(rng) for _ in range(500))
    assert missed and feasible
    print('scalar tests, missed true far, identities, routes with margin',4000,missed,500,feasible)
