"""Verify both normalizations, exact worst loads, and a ladder reweighting."""
from fractions import Fraction as F
from itertools import product
from curve_grid import cube
from curve_balance import iterate,load,matrices
from random_curve import projection
from deficit import div
from test_curve_pivot_sweep import ladder


def mv(A,x):
    return [sum(a*b for a,b in zip(row,x)) for row in A]


def check(n,edges,u,K,brute=False):
    u = list(map(F,u))
    m = len(edges)
    for step,(v,J,R,loads) in enumerate(iterate(n,edges,u,K)):
        if not step:
            initial = max(loads)
        assert all(a>=1 for a in v)
        assert sum(a*a for a in v)<=4*m
        assert [g*a for g,a in zip(loads,v)]==mv([list(map(abs,r)) for r in J],v)
    assert max(loads)<=K
    i = loads.index(max(loads))
    f = [a*(1 if x>=0 else -1) for a,x in zip(u,R[i])]
    r = [(a/b)**2 for a,b in zip(v,u)]
    q = projection(n,edges,r,[t*x for t,x in zip(r,f)])
    current = [a-b for a,b in zip(f,q)]
    assert div(n,edges,current)==div(n,edges,f)
    assert current[i]==u[i]*max(loads)
    assert mv(R,[x/a for x,a in zip(f,u)])==[x/a for x,a in zip(current,u)]
    if brute:
        assert max(max(map(abs,mv(R,x))) for x in product([-1,1],repeat=m))==max(loads)
    # Transfer identity for a fresh diagonal perturbation.
    v1 = [a*(1+F((-1)**k,512)) for k,a in enumerate(v)]
    _,T = matrices(n,edges,u,v1)
    for j in range(m):
        col = [row[j] for row in R]
        z = [((a/b)**2-1)*x for a,b,x in zip(v,v1,col)]
        assert [t[j]-x for t,x in zip(T,col)]==[a-b for a,b in zip(z,mv(T,z))]
    print('vertices edges iterations load_x1000_before_after',n,m,step,
          int(initial*1000),int(max(loads)*1000))


def chain(k):
    # Series compression. Each k^2-1 edge rung has unit resistances.
    # The shortcut is also compressed. Width one on every physical edge.
    m = k**3+2*k+1
    edges = [(0,1,1)]
    length = [k-1]
    for z in range(1,k+1):
        a = 2*z
        edges.extend(((a-2,a,1),(a-1,a+1,1),(a,a+1,1)))
        length.extend((1,1,k*k-1))
    # Two stems and the return path taken together.
    edges.append((2*k,2*k+1,1))
    length.append(3)
    n = 2*k+2
    def groups(v):
        r = [F(e)*a*a for e,a in zip(length,v)]
        R = []
        for i in range(len(edges)):
            f = [F(j==i) for j in range(len(edges))]
            q = projection(n,edges,r,[a*b for a,b in zip(f,r)])
            R.append([a-b for a,b in zip(f,q)])
        return list(map(list,zip(*R)))
    old = groups([1]*len(edges))
    assert sum(map(abs,old[0][3:-1:3]))==ladder(k,F(1))
    v = [k if z!=k*k-1 else 1 for z in length]
    new = groups(v)
    assert sum(t*t*l for t,l in zip(v,length))<=5*(m+1)
    assert max(load(new))<=6
    print('compressed ladder length old_new_load_x1000',k,int(1000*max(load(old))),
          int(1000*max(load(new))))


if __name__=='__main__':
    n,edges = cube(3,126,True)
    check(n,edges,[1]*len(edges),F(23,10))
    check(4,[(0,1,1),(0,2,1),(2,3,1),(3,1,1),(3,0,1),(0,1,1)],
          [1,8,32,16,64,2],F(2),True)
    for k in (4,8,16):
        chain(k)
