"""Integer and rational checks of the ordered projection and the two-rail strip."""
from random import Random
from fractions import Fraction as Q

from curve_grid import cube
from flow_order import bfs, sweep, div, recover, residual, mass
from test_flow_cut_lift import unit_optimum


def strip(l):
    # The reflection in y=1/2 and z=0 exchanges source and sink.
    A = [(i,0,0) for i in range(l+1)]
    B = [(i,1,0) for i in range(l+1)]
    labels = {A[0]:0,B[0]:1}
    edges = []
    def path(nodes):
        for a,b in zip(nodes,nodes[1:]):
            assert sum(abs(i-j) for i,j in zip(a,b))==1
            i = labels.setdefault(a,len(labels))
            j = labels.setdefault(b,len(labels))
            edges.append((i,j,1))
    path(A)
    path(B[::-1])
    for i in range(1,l):
        path([B[i],A[i]])
    path([A[0]]+[(i,0,1) for i in range(l+1)]+[(l,1,1),B[l]])
    path([A[l],(l,0,-1)]+[(i,1,-1) for i in reversed(range(l+1))]+[B[0]])
    assert len(set(frozenset((a,b)) for a,b,u in edges))==len(edges)==5*l+5
    return len(labels),edges


def check_strip(l):
    n,e = strip(l)
    b = [2,-2]+[0]*(n-2)
    x = [0]*len(e)
    levels = bfs(n,e,b,x)
    assert levels[1]==2*l+3
    cut,z,p = sweep(n,e,b,x,levels)
    assert not cut and div(n,e,z)==b
    assert sum(z)==4*l+6 and all(v in (0,1) for v in z)
    assert recover(n,e,z,b)==z
    print('strip length m sweep_flow',l,len(e),div(n,e,z)[0])


def test_sweeps():
    rng = Random(1011)
    infeasible = 0
    rounded_bound_checks = 0
    ratio = Q(0)
    for _ in range(600):
        n = rng.randint(2,13)
        e = [(*rng.sample(range(n),2),rng.randint(1,8)) for _ in range(3*n)]
        g = [rng.randint(1,8) for _ in e]
        x = [Q(rng.randint(0,4*u),4) for a,v,u in e]
        f = [rng.randint(0,u) for a,v,u in e]
        b = div(n,e,f)
        if rng.randrange(4)==0:
            b[0] += 23
            b[1] -= 23
            f = None
        level = [rng.randrange(5) for _ in range(n)]
        cut,z,p = sweep(n,e,b,x,level,g)
        if cut:
            assert f is None
            infeasible += 1
            continue
        c2,w,_ = sweep(n,e,b,x,level,g,2**16)
        assert not c2
        for vec in (z,w):
            assert all(0<=t<=u for t,(_,_,u) in zip(vec,e))
            d = residual(n,e,vec,b)
            for t in set(level):
                assert sum(r for j,r in enumerate(d) if level[j]<=t)<=0
        dual = sum(y*a for y,a in zip(p,residual(n,e,x,b)))/2
        cost = gap = 0
        for i,((a,v,u),t,r,h) in enumerate(zip(e,x,z,g)):
            k = p[a]-p[v]
            assert r==min(u,max(0,t+h*k))
            price = abs(k)/2
            cap = u-t if k>0 else t
            used = min(cap,price*h)
            dual -= price*used-Q(used**2,2*h)
            cost += Q((r-t)**2,2*h)
            if f:
                gap += Q((r-t)*(f[i]-t),h)
        assert dual>=cost/4
        if cost:
            ratio = max(ratio,cost/dual)
        if f:
            eta = Q(n*sum(g),2*2**32)
            assert sum(Q((a-y)*(t-y),h)-Q((a-y)**2,2*h)
                       for a,y,t,h in zip(w,x,f,g))>=-eta
            rounded_bound_checks += 1
            assert gap>=cost
            assert dual<=sum(Q((a-y)**2,2*h) for a,y,h in zip(f,x,g))
    assert infeasible and ratio and rounded_bound_checks>=400
    print('rational tests, prefix refutations, largest cost/dual',600,infeasible,round(float(ratio),5))


def prescribed_potentials():
    # Generate the true closest flow together with its optimal potential.
    rng = Random(608)
    for _ in range(150):
        n = rng.randrange(3,18)
        e = [(*rng.sample(range(n),2),rng.randrange(1,16)) for _ in range(4*n)]
        g = [rng.randrange(1,5) for _ in e]
        x = [Q(rng.randrange(4*u+1),4) for a,v,u in e]
        p = [Q(rng.randrange(8),2) for _ in range(n)]
        f = [min(u,max(0,t+h*(p[i]-p[j]))) for (i,j,u),t,h in zip(e,x,g)]
        b = div(n,e,f)
        cut,z,_ = sweep(n,e,b,x,[-s for s in p],g)
        assert cut is None
        energy = lambda w:sum(Q((a-t)**2,h) for a,t,h in zip(w,x,g))
        assert energy(f)<=energy(z)<=4*energy(f)
    print('prescribed closest flows and dual order checks',150)


def cube_test():
    for faces in [False,True]:
        for l in [3,4,6,8]:
            n,e = cube(l,42,faces)
            F = unit_optimum(n,e)
            b = [F,-F]+[0]*(n-2)
            x = [0]*len(e)
            for j in range(12):
                cut,z,_ = sweep(n,e,b,x,bfs(n,e,b,x,j%2),grid=2**24)
                assert cut is None
                f = recover(n,e,z,b)
                if f is not None:
                    break
                x = [(a+w)/Q(2) for a,w in zip(x,z)]
            print('BFS faces L m target rounds recovered last_defect',int(faces),l,len(e),F,
                  j+1,f is not None,round(float(mass(residual(n,e,z,b))),5))


if __name__=='__main__':
    test_sweeps()
    prescribed_potentials()
    for l in [8,32,128,512,2048]:
        check_strip(l)
    cube_test()
