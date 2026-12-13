"""Rational identities for common, net-cycle and cut actions."""
from fractions import Fraction as Q
from random import Random
from curve_grid import cube
from random_curve import lift
from test_curve_draw import tree_test,down


def test(L,seed,symmetric=False):
    rng = Random(seed)
    n,raw = cube(L,seed,True)
    edges,_ = lift(raw,0,1)
    q = len(edges)//2
    s = [Q(rng.randint(1,15))*Q(2)**rng.randint(-8,8) for _ in edges]
    x = [Q(rng.randint(-8,8),8) for _ in edges]
    x[0] = Q(1)
    if symmetric:
        s[q:] = s[:q]
        x[q:] = x[:q]
    z = [t**5 for t in x]
    Z = sum(t*t for t in z)
    floor = sum(t**6 for t in x)/(2*q)
    a = [t**4+floor for t in x]
    h = [max(s[i],s[i+q]) for i in range(q)]
    t = [min(s[i],s[i+q]) for i in range(q)]
    d = [1+(t[i]/h[i])**2 for i in range(q)]
    r = [(t[i]/s[i])**2/d[i] for i in range(q)]
    T,cols,swaps = tree_test(n,edges[:q],rng,t)
    energy = cost = mass = 0
    count = [0,0,0]
    for i in range(2*q):
        j = i%q
        if i<q:
            V = {j:s[j]/h[j],j+q:s[j+q]/h[j]}
            unit = 1/h[j]
            w = sum(z[k]*v for k,v in V.items())/d[j]
            kind = 0
        else:
            V = {}
            w = t[j]*(z[j]/s[j]-z[j+q]/s[j+q])
            if j in T:
                kind = 2
                unit = t[j]
                w /= d[j]
                for k,b in cols[j].items():
                    V[k] = b*t[j]/s[k]
                    V[k+q] = -b*t[j]/s[k+q]
                for e in range(q):
                    if e not in T:
                        assert not sum(V.get(k,0)*s[k]*b for k,b in cols[e].items())
                assert all(V[k]*s[k]==-V[k+q]*s[k+q] for k in cols[j])
            else:
                kind = 1
                unit = 1/t[j]
                for k,b in cols[j].items():
                    V[k] = b*r[k]*s[k]/t[j]
                    V[k+q] = -b*(1-r[k])*s[k+q]/t[j]
                    assert V[k]/s[k]-V[k+q]/s[k+q]==b/t[j]
                    assert max(s[k]*r[k],s[k+q]*(1-r[k]))<=t[k]
        if kind!=2:
            bal = [0]*n
            for k,v in V.items():
                u,b,_ = edges[k]
                bal[u] += v/s[k]
                bal[b] -= v/s[k]
            assert not any(bal)
        assert max(map(abs,V.values()))<=2
        step = down(unit/2)
        U = unit/step
        assert 2<=U<4
        mass += abs(w)*U
        assert abs(w)*U*(step/unit)==abs(w)
        energy += w*sum(z[k]*v for k,v in V.items())
        cost += abs(w)*sum(a[k]*abs(v) for k,v in V.items())
        count[kind] += bool(w)
    assert energy==Z and mass*floor<=192*Z
    A = [a[j]+a[j+q] for j in range(q)]
    base = sum(v*v for v in A)
    cross = sum(A[e]*A[f]*t[f]/t[e] for e in range(q) if e not in T
                for f in cols[e] if f!=e)
    assert cost<=6*(base+cross)
    if symmetric:
        assert count[1:]==[0,0]
        assert cost==sum(abs(v)*b for v,b in zip(z,a))
    print('L symmetric swaps common cycles cuts',L,int(symmetric),swaps,*count)


if __name__=='__main__':
    for L in (3,4,5):
        for symmetric in (False,True):
            test(L,L+123,symmetric)
