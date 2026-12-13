"""Checks of budget separation and exact certificates. No NumPy required."""
from fractions import Fraction as Q
from random import Random

from flow_march import march, spend, backward
from flow_march_quad import reach_times, response, upper_plane, ray_search
from flow_order_bridge import bridge
from deficit import div,mass,round_deficit
from curve_grid import cube
from test_flow_cut_lift import unit_optimum


def data(rng):
    n = rng.randint(2,16)
    ar = [(rng.randrange(v),v,rng.randint(1,20),rng.randrange(8)) for v in range(1,n)]
    ar += [(*rng.sample(range(n),2),rng.randint(1,20),rng.randrange(12))
           for _ in range(4*n)]
    return n,ar


def linear():
    rng = Random(51234)
    for _ in range(250):
        n,ar = data(rng)
        b = [0]+[rng.randrange(35) for _ in range(n-1)]
        d = [0]+[rng.randrange(20) for _ in range(n-1)]
        S = march(n,ar,b)
        t,settled,parents = S
        assert spend(n,ar,t)==b
        x,r = backward(ar,S,d)
        assert div(n,[e[:3] for e in ar],x)==[sum(d)]+[-z for z in d[1:]]
        assert all(0<=y<=r[v]*c for y,(u,v,c,w) in zip(x,ar))
        price = sum(z*h for z,h in zip(t,d))
        assert price==sum(y*w for y,(_,_,_,w) in zip(x,ar))+sum(i*j for i,j in zip(r,b))
        z = [0]+[rng.randrange(50) for _ in range(n-1)]
        T = march(n,ar,z)[0]
        assert sum(h*(s-a) for h,s,a in zip(d,T,t))<=sum(y*(u-v) for y,u,v in zip(r,z,b))
    print('linear capacities multi-demand and zero budgets',250)


def quadratic():
    rng = Random(15634)
    for j in range(350):
        n,ar = data(rng)
        b = [0]+[rng.randint(int(j%3!=0),2500) for _ in range(n-1)]
        state = reach_times(n,ar,b)
        t,seq = state
        flow,S = response(n,ar,t)
        for v in seq[1:]:
            prev = sum(min(c,max(0,t[v]-1-t[u]-w))*
                       (2*(t[v]-1-t[u]-w)-min(c,max(0,t[v]-1-t[u]-w)))
                       for u,a,c,w in ar if a==v)
            assert b[v]<=S[v]<=b[v]+2*sum(c for u,a,c,w in ar if a==v)
            if b[v]:
                assert prev<b[v]
            else:
                assert min(t[u]+w for u,a,c,w in ar if a==v)==t[v]
        if not j%3:
            continue
        F = rng.randint(1,30)
        for den in (None,16):
            val,g,err,C = upper_plane(n,ar,F,state,den)
            assert C==S and val==2*F*t[1]-sum(S)
            if den is None:
                assert err==0
            else:
                assert 0<=err<=Q(2*sum(c for u,v,c,w in ar)*max(t),den)
            r = [0]+[rng.randrange(1,3000) for _ in range(n-1)]
            z = reach_times(n,ar,r)[0]
            _,cost = response(n,ar,z)
            estimate = val+err+sum(a*(x-y) for a,x,y in zip(g,cost,S))
            assert 2*F*z[1]-sum(cost)<=estimate
    print('quadratic tick roots and reverse error',350)


def cut_from_flow(n,edges,x):
    adj = [[] for _ in range(n)]
    for (u,v,c),f in zip(edges,x):
        if f<c:
            adj[u].append(v)
        if f>0:
            adj[v].append(u)
    reached = {0}
    todo = [0]
    for v in todo:
        for u in adj[v]:
            if u not in reached:
                reached.add(u)
                todo.append(u)
    return reached


def certified_dimension(rows):
    """Greedy floating search. Only exact right-inverse inequalities certify rank."""
    from math import isqrt
    def dot(u,v):
        return sum(x*y for x,y in zip(u,v))
    scale = 1<<32
    normed = []
    for v in rows:
        size = isqrt(dot(v,v))+1
        normed.append(([a/size for a in v],v,size))
    X,basis,keep = [],[],[]
    for row,v,size in normed:
        w = list(row)
        for q in basis:
            a = dot(w,q)
            w = [x-a*y for x,y in zip(w,q)]
        z = dot(w,w)
        if z<1/256**2:
            continue
        q = [x/z for x in w]
        coeff = [dot(row,x) for x in X]
        if sum(dot(x,x) for x in X)+(1+dot(coeff,coeff))/z>255**2:
            continue
        for i,a in enumerate(coeff):
            X[i] = [x-a*y for x,y in zip(X[i],q)]
        X.append(q)
        basis.append([x/z**0.5 for x in w])
        keep.append((v,size))
    cols = [[round(x*scale) for x in w] for w in X]
    assert sum(dot(x,x) for x in cols)<=256**2*scale**2
    for i,(v,size) in enumerate(keep):
        err2 = sum((dot(v,x)-int(i==j)*size*scale)**2 for j,x in enumerate(cols))
        assert 16*len(cols)*err2 < (size*scale)**2
    return len(cols)


def adaptive(n,e,F,limit=100):
    U = 1<<18
    reachable = sorted(cut_from_flow(n,e,[0]*len(e)))
    rel = {v:i for i,v in enumerate(reachable)}
    n = len(rel)
    edges = [(rel[u],rel[v],c) for u,v,c in e if u in rel and v in rel]
    arcs = [(u,v,U*c,0) for u,v,c in edges]
    beta = [0]+[U*U]*(n-1)
    normals = []
    best = sum(c for u,v,c in e)+1
    for j in range(1,limit+1):
        state = reach_times(n,arcs,beta)
        times,seq = state
        val,slp,err,S = upper_plane(n,arcs,F*U,state,1<<20)
        normals.append([int(g*(1<<20)) for g in slp])
        flow,_ = response(n,arcs,times)
        d = div(n,edges,flow)
        d[0] -= F*U
        d[1] += F*U
        best = min(best,mass(d)/U)
        if mass(d)<U:
            b = [F,-F]+[0]*(n-2)
            z = round_deficit(n,edges,flow,U,b)
            assert div(n,edges,z)==b and all(0<=f<=c for f,(_,_,c) in zip(z,edges))
            cut = cut_from_flow(n,edges,z)
            assert 1 not in cut and sum(c for u,v,c in edges if u in cut and v not in cut)==F
            return j,round(best,5),certified_dimension(normals)
        beta = [0]+[max(1,(x+round(y*(1+g)))//2)
                     for x,y,g in zip(beta[1:],S[1:],slp[1:])]
    return None,round(best,5),certified_dimension(normals)


def grids():
    for h in (8,32,128,512):
        n,e,_ = bridge(h)
        print('bridge depth m pass best_mass dim_lb',h,len(e),*adaptive(n,e,2),flush=True)
    for l in (3,4,6,8):
        n,e = cube(l,42,True)
        F = unit_optimum(n,e)
        print('wired side m target pass best_mass dim_lb',l,len(e),F,*adaptive(n,e,F),flush=True)


def ray():
    # Ground-truth profiles for controlled KKT tests. Path flux is one per lane.
    rng = Random(17441)
    most = 0
    for _ in range(80):
        lanes = rng.randint(1,7)
        e = []
        n = 2
        times = [0,None]
        for i in range(lanes):
            h = rng.randint(2,12)
            path = [0]+list(range(n,n+h))+[1]
            times.extend(range(1,h+1))
            n += h
            for j,(u,v) in enumerate(zip(path,path[1:])):
                e.append((u,v,1 if j==h else rng.randint(1,4)))
        for i in range(2*n):
            a,v = rng.sample(range(2,n),2)
            if times[a]>=times[v]:
                e.append((a,v,rng.randint(1,5)))
        F = 1+sum(c for u,v,c in e)
        M = 8+n+len(e)+2*F
        W = 64*M*M
        times[1] = W+F-lanes
        arcs = [(u,v,c,0) for u,v,c in e]+[(0,1,F,W)]
        x,B = response(n,arcs,times)
        assert div(n,e+[(0,1,F)],x)==[F,-F]+[0]*(n-2)
        profile = [Q(z,sum(B)) for z in B]
        f,j = ray_search(n,e,profile)
        assert div(n,e,f)==[lanes,-lanes]+[0]*(n-2)
        assert 1 not in cut_from_flow(n,e,f)
        most = max(most,j)
    print('known KKT ray tests max_steps',80,most)


if __name__=='__main__':
    linear()
    quadratic()
    ray()
    grids()
