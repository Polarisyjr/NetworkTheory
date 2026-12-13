"""Exact finite-walk moments on weighted, punctured, face-terminal 3D grids."""
from fractions import Fraction as F
from random import Random
from curve_packets import Walk,estimate
from curve_grid import cube
from random_curve import projection


def trial(seed):
    n,g = cube(3,seed,True)
    edges = [(i,j,(1+(k*3+seed)%4)**2) for k,(i,j,_) in enumerate(g)]
    N = len(edges)
    T = 8
    chain = Walk(n,edges,T)
    deg = [row[-1] for row in chain.ends]
    roots = [1+(k*3+seed)%4 for k in range(N)]
    x = {0:F(1),N//2:F(-1,2),N-1:F(1,4)}
    signed = [F(0)]*n
    unsigned = [F(0)]*n
    for e,(a,b,w) in enumerate(edges):
        signed[a] += roots[e]*x.get(e,F(0))/2
        signed[b] -= roots[e]*x.get(e,F(0))/2
        unsigned[a] += F(w,2)
        unsigned[b] += F(w,2)
    y = [F(0)]*N
    for _ in range(T):
        for f,(a,b,w) in enumerate(edges):
            second = unsigned[a]/deg[a]+unsigned[b]/deg[b]
            assert second==1
            y[f] += roots[f]*(signed[a]/deg[a]-signed[b]/deg[b])
        def step(v):
            u = [z/2 for z in v]
            for i,j,w in edges:
                u[i] += v[j]*F(w,2*deg[j])
                u[j] += v[i]*F(w,2*deg[i])
            return u
        unsigned,signed = step(unsigned),step(signed)
    # Compare the mean to the truncated stationary iteration in edge space.
    ref = [F(0)]*N
    for _ in range(T):
        div = [F(0)]*n
        for e,(a,b,w) in enumerate(edges):
            d = roots[e]*(x.get(e,0)-ref[e])
            div[a] += d
            div[b] -= d
        for e,(a,b,w) in enumerate(edges):
            ref[e] += roots[e]*(div[a]/deg[a]-div[b]/deg[b])/2
    assert ref==y
    H = [F(1,w) for i,j,w in edges]
    flow = projection(n,edges,H,[F(x.get(e,0),roots[e]) for e in range(N)])
    exact = [x.get(i,0)-flow[i]/roots[i] for i in range(N)]
    assert sum((a-b)**2 for a,b in zip(y,exact))<sum(a*a for a in exact)
    sketch,count = estimate(chain.draw,x,1024,9,Random(seed))
    assert max(abs(sketch.get(i,0)-v) for i,v in enumerate(y))<.25
    # Exact two-endpoint identity in normalized units, including time drift.
    change = [F((-1)**e,64) if e in x else F(0) for e in range(N)]
    H1 = [(1+q)*w for q,w in zip(change,H)]
    load = [F(x.get(i,0),roots[i]) for i in range(N)]
    c = [F(i%3-1) for i in range(N)]
    dt = F(1,128)
    v = projection(n,edges,H,[-z for z in c])
    pitch = [F(i-1,32) if i in x else F(0) for i in range(N)]
    right = projection(n,edges,H1,[a+b-dt*d for a,b,d in zip(load,pitch,c)])
    correction = [b-(j-w)*(q+dt*s)
                  for b,j,w,q,s in zip(pitch,H1,H,flow,v)]
    assert all(not z or i in x for i,z in enumerate(correction))
    diff = projection(n,edges,H1,correction)
    assert all(a+dt*b+d==z for a,b,d,z in zip(flow,v,diff,right))
    # The series in the old normalized basis.
    h = [b*w for b,w in zip(correction,roots)]
    term = h
    approx = [F(0)]*N
    for _ in range(5):
        r = projection(n,edges,H,[a/b for a,b in zip(term,roots)])
        term = [-a*b/w for a,b,w in zip(change,r,roots)]
        approx = [a+b/w for a,b,w in zip(approx,r,roots)]
    assert sum((a-b/w)**2 for a,b,w in zip(approx,diff,roots))<=4*sum(a*a for a in h)/64**10
    print('seed arcs moment_checks samples',seed,N,N*T,count)


if __name__ == '__main__':
    for seed in (126,451):
        trial(seed)
