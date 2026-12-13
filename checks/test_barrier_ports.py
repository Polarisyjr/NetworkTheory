"""Exact checks of deletion/contraction, nonlinear response and reference bounds."""
from fractions import Fraction as F
from random import Random
from test_barrier_reduce import solve,mv,sub,grad


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def run(rng,mode):
    n = rng.randint(5,8)
    # A path grounds the last point. Add random weighted linear links.
    L = [[F() for _ in range(n)] for _ in range(n)]
    for a,b in [(i,i+1) for i in range(n-1)]+[rng.sample(range(n),2) for _ in range(n)]:
        w = F(rng.randint(1,4))
        L[a][a] += w
        L[b][b] += w
        L[a][b] -= w
        L[b][a] -= w
    S = [[],[(0,1),(1,0)],[(0,1),(1,2),(2,0)],
         [(i,i+1) for i in range(n-1)]+[(n-1,0)]][mode]
    G = [(0,1),(0,2)]+[rng.sample(range(n),2) for _ in range(4)]
    cols = [[F(int(a==i)-int(b==i))*w for i in range(n)]
            for (a,b),w in zip(G+S,[rng.randint(1,3) for _ in G+S])]
    k = len(G)
    K = [[v+sum(row[i]*row[j] for row in cols[:k]) for j,v in enumerate(r)]
         for i,r in enumerate(L)]
    labels = list(range(n))
    for a,b in S:
        labels = [labels[b] if j==labels[a] else j for j in labels]

    def project(mat,f,group):
        free = sorted(set(group)-{group[-1]})
        def reduce_sum(v):
            return [sum(x for x,j in zip(v,group) if j==a) for a in free]
        A = [reduce_sum([sum(v for v,j in zip(row,group) if j==b) for row in mat])
             for b in free]
        sol = dict(zip(free,solve(A,reduce_sum(f))))
        return [sol.get(j,F()) for j in group]

    def loads(x):
        return [dot(row,x) for row in zip(*cols)]
    def normal(f):
        return [dot(row,f) for row in cols]

    X = [project(K,row,list(range(n))) for row in cols[:k]]
    Y = [project(K,row,labels) for row in cols[:k]]
    W = [sub(a,b) for a,b in zip(X,Y)]
    U = [[int(i==j)-dot(row,col) for j,col in enumerate(X)]
         for i,row in enumerate(cols[:k])]
    J = [[dot(row,col) for col in W] for row in cols[:k]]
    assert J==[[dot(row,mv(K,col)) for col in W] for row in W]
    M = [[2*u+j-int(a==b) for b,(u,j) in enumerate(zip(r,s))]
         for a,(r,s) in enumerate(zip(U,J))]
    anchors = [rng.choice([(3,4,5),(4,3,5),(5,12,13),(8,15,17)]) for _ in cols]
    u,v = [],[]
    for a,b,c in anchors:
        old = F(a,a+b)
        root = F(c*(a+b),a*b)
        x = old+F(rng.randint(-7,7),20000)
        t = root*(x-old)
        z = (grad(x)-grad(old))/root
        assert abs(t-z)<=t*z
        ratio = (1/x**2+1/(1-x)**2)/root**2
        assert (ratio-1)**2<=ratio*(t+z)**2
        u.append(t)
        v.append(z)
    Ru = normal(project(L,loads(u),list(range(n))))
    e = [a+b for a,b in zip(v,Ru)]
    b = max(map(abs,e))
    assert b<1
    assert sum(abs(x) for x in sub(v,u))<=dot(e,e)/(1-b)**2
    d = sub(v,u)
    Parg = [2*(a-z) for a,z in zip(e,d)]
    Kfull = [[x+sum(r[i]*r[j] for r in cols)
              for j,x in enumerate(row)] for i,row in enumerate(L)]
    base = sub(Parg,normal(project(Kfull,loads(Parg),list(range(n)))))
    assert base==[2*x for x in u]
    linear = dot(u,Ru)
    full = [dot(row,project(Kfull,row,list(range(n)))) for row in cols]
    primal = [U[i][i]+J[i][i] for i in range(k)]
    dual = [1-U[i][i] for i in range(k)]
    assert sum(primal)<=len(cols)-sum(full)
    assert sum(dual)<=sum(full)
    assert all(x*x<=p*(linear+dot(u[:k],u[:k])) for p,x in zip(primal,u[:k]))
    assert all(x*x<=p*(linear+dot(Ru[:k],Ru[:k])) for p,x in zip(dual,Ru[:k]))
    t = sub(e[:k],d[:k])
    w = [x+y for x,y in zip(u[:k],v[:k])]
    diff = sub(sub(w,e[:k]),mv(M,t))
    charge = dot(e[k:],e[k:])/(1-max(map(abs,e[k:]),default=F()))
    energy = dot(t,mv(J,t))
    assert all(x*x<=J[i][i]*(energy+charge) for i,x in enumerate(diff))
    # Change only the G inputs, keep the S forcing fixed. Choose the new
    # point by solving an exact linear system with positive secant slopes.
    slopes = [a/z if z else F(1) for a,z in zip(v[k:],u[k:])]
    t2 = [x+F(rng.randint(-5,5),17) for x in t]
    K2 = [[v0+sum(s*row[i]*row[j] for s,row in zip(slopes,cols[k:]))
           for j,v0 in enumerate(r)] for i,r in enumerate(K)]
    load = loads(t2+[s*a for s,a in zip(slopes,e[k:])])
    drop = normal(project(K2,load,list(range(n))))[:k]
    u2 = sub(t2,drop)
    dt = sub(t2,t)
    change = sub([2*x-h for x,h in zip(sub(u2,u[:k]),dt)],mv(M,dt))
    assert all(z*z<=J[i][i]*dot(dt,mv(J,dt)) for i,z in enumerate(change))


if __name__=='__main__':
    rng = Random(1125)
    for j in range(160):
        run(rng,j%4)
    print('exact systems, parallel, cyclic, fully contracted',160,40,40,40)
