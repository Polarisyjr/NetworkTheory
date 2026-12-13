"""Exact brackets for the change of sign, and grid/weight checks."""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt


def bounds(x,derivative=False):
    # Outward bounds for a positive argument.
    assert x>0
    scale = 1<<60
    a = isqrt(int((4+x*x)*scale**2))
    lo,hi = Q(a,scale),Q(a+1,scale)
    assert lo**2<=4+x*x<hi**2
    if derivative:
        return 1/(hi*(2+hi)),1/(lo*(2+lo))
    return x/(4+2*hi),x/(4+2*lo)


def signal(t,u,derivative=False):
    lo = hi = 0
    for a,b in [(Q(8,5),1),(Q(2,5),-1),(Q(4,3),-2),(Q(2,3),2)]:
        if derivative:
            b *= a
            l,r = bounds(a*u,True)[0],bounds(a*t,True)[1]
        else:
            assert t==u
            l,r = bounds(a*t)
        lo += min(b*l,b*r)
        hi += max(b*l,b*r)
    return lo,hi


def grid(k):
    seen = set()
    degree = Counter()
    mass = Q(0)
    cells = 0

    def route(path,forward,w=Q(1)):
        nonlocal mass
        length = len(path)-1
        r = Q(2*forward-length,length)
        for a,b in zip(path,path[1:]):
            assert sum(abs(x-y) for x,y in zip(a,b))==1
            edge = tuple(sorted((a,b)))
            assert edge not in seen
            seen.add(edge)
            degree.update((a,b))
            mass += w
        return Counter({(1+r)/w:1,(1-r)/w:-1}) if r else Counter()

    def neutral(path):
        assert len(path)%2
        assert not route(path,len(path)//2)

    def arm(y,z,back):
        nonlocal cells
        for j in range(k*k):
            a = 12*j
            b = a+10
            if j:
                neutral([(x,y,z) for x in range(a-2,a+1)])
            coeff = Counter()
            for dy,num,w in [(0,8,Q(6,5)),(-1,4,Q(1)),(1,4,Q(2))]:
                path = [(x,y+dy,z) for x in range(a,b+1)]
                if dy:
                    path = [(a,y,z)]+path+[(b,y,z)]
                coeff.update(route(path[::-1] if back else path,num,w))
            assert not any(coeff.values())
            cells += 1

    end = 12*k*k-2
    neutral([(0,y,0) for y in range(5)])
    for z in range(2,2*k+1,2):
        for y in (0,4):
            neutral([(0,y,r) for r in range(z-2,z+1)])
            arm(y,z,y==4)
        neutral([(end,0,z)]+[(end+1,y,z) for y in range(5)]+[(end,4,z)])
    route([(0,0,0),(0,0,-1)],1)
    m = len(seen)
    assert cells==2*k**3 and m==72*k**3+6*k+5
    assert mass==m+14*cells and mass<=2*m
    assert Counter(degree.values())==+Counter({1:1,2:len(degree)-4*k**3-2,
                                      3:1,4:4*k**3-2*(k-1),5:2*(k-1)})
    print(k,m,cells,mass)


if __name__=='__main__':
    t,u = Q(4),Q(21,5)
    assert signal(t,t)[1]<-Q(7,10000)
    assert signal(u,u)[0]>Q(6,10000)
    assert signal(t,u,True)[0]>Q(1,1000)
    assert 2*bounds(Q(10))[0]>Q(4,5)
    print('certified crossing in [4,4.2], slope > 1/1000')
    for k in (1,2,4,8):
        grid(k)
