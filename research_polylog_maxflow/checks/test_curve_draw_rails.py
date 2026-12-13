"""Rational checks and explicit small models of the forced detours."""
from collections import defaultdict,deque
from fractions import Fraction as F
from math import isqrt


def geometry(k,L,copies):
    assert copies<=k//(2*L+4)
    arcs = []
    gates = []
    def path(*points):
        for a,b in zip(points,points[1:]):
            step = tuple((j>i)-(j<i) for i,j in zip(a,b))
            assert sum(map(abs,step))==1
            while a!=b:
                v = tuple(i+d for i,d in zip(a,step))
                arcs.append((a,v))
                a = v
    for r in range(copies):
        z = L+2+r*(2*L+4)
        for j in range(1,k):
            zz = z+(-1)**j
            for y in (1,2):
                path((j,y,z),(j+1,y,z))
                path((j+1,y,z),(j+1,y,zz),(j,y,zz),(j,y,z))
        for j in range(1,k+1):
            gates.append(len(arcs))
            path((j,1,z),(j,2,z))
        path((k,1,z),(k+L,1,z),(k+L,2,z),(k,2,z))
        zz = z+(-1)**k*L
        path((k,2,z),(k,2,zz),(k,1,zz),(k,1,z))
        path((1,0,z),(1,1,z))
        path((1,2,z),(1,2*k,z))
    assert len(arcs)==copies*(8*(k-1)+k+2*(2*L+1)+2*k-1)
    assert all(0<=min(p)<=max(p)<=2*k for e in arcs for p in e)
    assert len({frozenset(e) for e in arcs})==len(arcs)
    def face(p):
        if p[1] in (0,2*k):
            return p[1]
        return p
    edges = [(face(u),face(v)) for u,v in arcs]
    assert len(set(edges))==len(edges)
    assert sum(u==0 for u,v in edges)==sum(v==2*k for u,v in edges)==copies
    start = k//8
    ban = {i for i in gates if arcs[i][0][0]>=start}
    adj = defaultdict(list)
    for i,(u,v) in enumerate(edges+[(2*k,0)]):
        if i not in ban:
            adj[u].append(v)
            adj[v].append(u)
    def dist(a,b):
        queue = deque([a])
        dd = {a:0}
        while queue:
            u = queue.popleft()
            if u==b:
                return dd[u]
            for v in adj[u]:
                if v not in dd:
                    dd[v] = dd[u]+1
                    queue.append(v)
        raise AssertionError
    lengths = [dist(*edges[i]) for i in gates if k<=3*arcs[i][0][0]<=2*k]
    assert min(lengths)>=F(k,6)
    print('side_length arms copies arcs min_detour',k,L,copies,len(edges),min(lengths))


def inv_bounds(x):
    x = F(x)
    m = 1<<96
    y = 4+x*x
    v = isqrt(y.numerator*m*m//y.denominator)
    pair = [F(1,2)+x/(2*(2+F(z,m))) for z in (v,v+1)]
    return min(pair),max(pair)


def bounds(kappa):
    R = 16*kappa
    K = 96*kappa
    delta = F(1,2**20*K)
    E = 64*delta
    b = F(R,32)
    L = 256*R*R
    d = 2*L+1
    k = 4096*R+4*L
    assert E<=F(1,80000*R)
    assert 4+(2*R+b)**2<=(F(21,10)*R)**2
    assert F(21,10)*R*(2+F(21,10)*R)<6*R**2
    lower = 2*b/(6*R**2)-E
    assert lower>2*E and lower-F(R,d)-E>E
    assert (512*R-2)*lower>4
    assert 2*b/(R-b)**2+E<F(7,100*R)
    assert 3*(F(65,1000)-E)>F(19,100)
    assert k//3-513*R>=F(k,6)
    assert F(2*R+b,d)<F(1,10)
    low,high = inv_bounds(1)
    assert low-inv_bounds(F(-1,3))[1]>F(15,100)
    assert low-inv_bounds(F(1,10))[1]>F(1,16)
    assert high+8*delta<F(2,3)
    assert (1-delta)*(R-b)/(1+2*delta)>4*kappa
    assert (R+1)*delta/8<R/100
    assert (2*R+1)*delta/8<R/100
    first = 1/(F(101,100)*R+b+2)-8*delta
    last = 1/(F(199,100)*R-b)+8*delta
    assert first*R>=F(90,100) and last*R<=F(52,100)
    print('kappa R length min_k',kappa,R,d,k)


if __name__=='__main__':
    for k in (48,81,120):
        geometry(k,4,k//24)
    for kappa in (2,16,1024,1<<30):
        bounds(kappa)
