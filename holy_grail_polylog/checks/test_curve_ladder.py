"""Unit grid embedding and rational inequalities for a forced change of scale."""
from fractions import Fraction as F
from math import isqrt


def ladder(k,h):
    assert k%21==0 and h>0
    edges = []
    def line(a,b):
        step = tuple(int(v>u)-int(v<u) for u,v in zip(a,b))
        assert sum(map(abs,step))==1
        while a!=b:
            v = tuple(u+s for u,s in zip(a,step))
            edges.append((a,v))
            a = v
    s,t = (0,0,0),(0,1,0)
    line(s,(0,0,3*h))
    line((0,1,3*h),t)
    for j in range(1,h+1):
        z = 3*j
        length = 4*k+1
        line((0,0,z),(length,0,z))
        line((length,0,z),(length,1,z))
        line((length,1,z),(0,1,z))
        for i in range(40*k//21):
            y = i//k
            a = 1+4*(i%k)
            start,end = (a,a+3) if y==0 else (length-a,length-a-3)
            for dz in (-1,1):
                line((end,y,z),(end,y,z+dz))
                line((end,y,z+dz),(start,y,z+dz))
                line((start,y,z+dz),(start,y,z))
    return edges,s,t


def inspect(k,h):
    edges,s,t = ladder(k,h)
    vertices = {v for e in edges for v in e}
    assert all(sum(abs(i-j) for i,j in zip(a,b))==1 for a,b in edges)
    assert len({frozenset(e) for e in edges})==len(edges)==h*(8*k+9+10*(40*k//21))
    assert len(edges)<=3*len(vertices)
    assert sum(s in e for e in edges)==sum(t in e for e in edges)==1
    reachable = {s}
    while True:
        new = {b for a,b in edges if a in reachable}
        if new<=reachable:
            break
        reachable |= new
    assert reachable==vertices
    print('grid k h vertices arcs',k,h,len(vertices),len(edges))


def faces(k,h,copies):
    edges,s,t = ladder(k,h)
    merged = set()
    for j in range(copies):
        def embed(u):
            x,y,z = u
            return (x+1,y+1,z+j*(3*h+3))
        body = [(embed(a),embed(b)) for a,b in edges]
        source = (1,0,embed(s)[2])
        sink = (0,2,embed(t)[2])
        assert all(a[0]>0 and a[1]>0 and b[0]>0 and b[1]>0 for a,b in body)
        assert not merged.intersection({v for e in body for v in e})
        merged.update(v for e in body for v in e)
        assert sum(abs(x-y) for x,y in zip(source,embed(s)))==1
        assert sum(abs(x-y) for x,y in zip(sink,embed(t)))==1
    print('face copies vertices arcs flow',copies,len(merged)+2,copies*(len(edges)+2),copies)


def rad(x):
    q = 4+x*x
    den = 1<<72
    lo = isqrt(q.numerator*den*den//q.denominator)
    assert lo*lo<=q*den*den<(lo+1)**2
    return F(lo,den),F(lo+1,den)


weights = [F(2,5),F(12,5)]+2*[F(6,25),F(-44,25)]


def value(t):
    lo = hi = 0
    for w in weights:
        x = w*t
        a,b = rad(x)
        vals = [x/(2*(2+v)) for v in (a,b)]
        lo += min(vals)
        hi += max(vals)
    return lo,hi


def crossing():
    a,b = F(29,10),F(3)
    assert value(a)[1]<F(-1,500) and value(b)[0]>F(1,500)
    slope = 0
    for w in weights:
        x = rad(w*b)[1] if w>0 else rad(w*a)[0]
        slope += w/(x*(2+x))
    assert slope>F(1,32)
    for _ in range(32):
        m = (a+b)/2
        l,u = value(m)
        if l>0:
            b = m
        else:
            assert u<0
            a = m
    print('root times 10^9 bracket',int(a*10**9),int(b*10**9)+1)


def scales(d):
    k = 21*2**d
    h = isqrt(k)
    z = 3*2**(d//3)
    assert z**3>=k
    m = h*(h*(8*k+9+10*(40*k//21))+2)
    P = (64*2*(m+1)*(m+1)-1).bit_length()
    L = 2**21*P
    r = F(1,4096*L)
    step = r/(16*L)
    delta = 10*r/L
    assert delta==160*step
    assert (2**28+8)*step<F(1,10000)
    assert h*step>2 and 8+80*h*z<k*step
    assert (40*k//21)*(2**20*step) - (8*k+3-3*(40*k//21))*(2**18*step)-9>k*step
    assert (2**28//32-2**20)*step-12*delta>step
    assert 2**18*step/200-4*delta>step
    print('d P guaranteed slack exponent',d,P,d//3)


if __name__=='__main__':
    for k,h in ((21,4),(42,6),(84,9)):
        inspect(k,h)
    faces(21,4,4)
    crossing()
    for d in (768,960,1152):
        scales(d)
