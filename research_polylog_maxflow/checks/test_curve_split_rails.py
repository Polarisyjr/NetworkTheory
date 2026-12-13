"""Rational checks and explicit small models of the forced detours."""
from collections import Counter,defaultdict,deque
from fractions import Fraction as F
from test_curve_draw_rails import inv_bounds


def geometry(k,L,copies):
    assert copies<=k//(2*L+4)
    assert k%2==1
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
            for y in (2,3):
                yy,zz = (y,z-1) if j%2 else (3*y-5,z)
                path((j,y,z),(j+1,y,z))
                path((j+1,y,z),(j+1,yy,zz),(j,yy,zz),(j,y,z))
        for j in range(1,k+1):
            gates.append(len(arcs))
            path((j,2,z),(j,3,z))
            path((j,2,z),(j,2,z+1),(j,3,z+1),(j,3,z))
        path((k,2,z),(k+L,2,z),(k+L,3,z),(k,3,z))
        path((k,3,z),(k,3,z-L),(k,2,z-L),(k,2,z))
        path((1,0,z),(1,2,z))
        path((1,3,z),(1,2*k,z))
    assert len(arcs)==copies*(8*(k-1)+4*k+2*(2*L+1)+2*k-1)
    # Each internal vertex is private to a single path.
    internal = [p for e in arcs for p in e if p[1] not in (0,2*k)]
    deg = Counter(internal)
    assert sum(d>2 for d in deg.values())==2*k*copies
    assert all(d in (2,5,6) for d in deg.values())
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
    # Remove one edge of each long rung, even if its position varies.
    ban |= {i+1+(i%3) for i in ban}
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
    print("side_length arms copies arcs min_detour",k,L,copies,len(edges),min(lengths))


def bounds(kappa):
    R = 64*kappa
    K = 192*kappa
    delta = F(1,2**20*K)
    E = 64*delta
    b = F(R,128)
    L = 512*R*R
    d = 2*L+1
    k = 4096*R+4*L+1
    assert E<=F(1,40000*R)
    assert 4+(R+b)**2<=(F(11,10)*R)**2
    assert F(11,10)*R*(2+F(11,10)*R)<2*R**2
    lower = b/(2*R**2)-E
    assert lower>2*E and lower-F(3*R,2*d)-E>E
    assert (1536*R-2)*lower>4
    small = F(R,2)-b
    big = F(3*R,2)-b
    assert F(4,3)*b*(1/small**2+1/big**2)+E<F(6,100*R)
    assert 3*(F(7,100)-E)>F(2,10)
    assert k//3-1537*R>=F(k,6)
    assert (3*R+b)/d<F(1,10)
    assert inv_bounds(1)[0]-inv_bounds(F(-1,3))[1]>F(15,100)
    assert inv_bounds(1)[0]-inv_bounds(F(1,10))[1]>F(1,16)
    assert inv_bounds(1)[1]+8*delta<F(2,3)
    assert (1-delta)*small/(1+2*delta)>4*kappa
    assert (2*R+1)*delta/8<R/100
    # A positive serial current rules out any voltage drop <= -t.
    assert 1/(R+b/3+2)-1/(F(3*R,2)-b/3)>2*E
    first = 1/(F(101,200)*R+b+2)-1/big-E
    last = 1/(F(199,200)*R-b)-1/(3*R+b+2)+E
    assert first*R>=F(120,100) and last*R<=F(70,100)
    print('kappa R length min_k',kappa,R,d,k)


if __name__=='__main__':
    for k in (49,81,121):
        geometry(k,4,k//24)
    for kappa in (2,16,1024,1<<30):
        bounds(kappa)
