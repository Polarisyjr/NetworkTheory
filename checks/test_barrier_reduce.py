"""Dense diagnostic with a manufactured stationary point and biased Schur graph."""
from random import Random
from math import sqrt


def mv(M,x):
    return [sum(a*b for a,b in zip(row,x)) for row in M]


def transpose(M):
    return list(zip(*M))


def product(M,N):
    return transpose([mv(M,col) for col in transpose(N)])


def solve(M,b):
    a = [list(r)+[t] for r,t in zip(M,b)]
    for j,row in enumerate(a):
        pivot = row[j]
        assert pivot>0
        a[j] = [v/pivot for v in row]
        for i,r in enumerate(a):
            if i!=j:
                a[i] = [v-r[j]*z for v,z in zip(r,a[j])]
    return [row[-1] for row in a]


def inverse(M):
    return [solve(M,[int(i==j) for i in range(len(M))]) for j in range(len(M))]


def sub(x,y):
    return [a-b for a,b in zip(x,y)]


def plusdiag(M,d):
    return [[v+(i==j)*d[i] for j,v in enumerate(r)] for i,r in enumerate(M)]


def grad(x):
    return 1/(1-x)-1/x


def hess(x):
    return 1/x**2+1/(1-x)**2


def clipped(x,a):
    width = min(a,1-a)/64
    u = min(max(x,a-width),a+width)
    return grad(u)+hess(u)*(x-u)


def inner(M,c):
    x = [.5]*len(c)
    for _ in range(100):
        g = [grad(u)+v+b for u,v,b in zip(x,mv(M,x),c)]
        if max(map(abs,g))<1e-12:
            return x
        d = solve(plusdiag(M,list(map(hess,x))),g)
        t = min(1.,*(.75*min(u,1-u)/abs(v) for u,v in zip(x,d) if v))
        x = [u-t*v for u,v in zip(x,d)]
    raise ArithmeticError('inner Newton')


def check_instance(rng):
    # Ground the last node. S edges only touch the first three and ground.
    n = 6
    L = [[float(i==j) for i in range(n)] for j in range(n)]
    def edge(limit):
        u,v = rng.sample(range(limit+1),2)
        w = rng.uniform(.5,3.)
        return [w*((u==i)-(v==i)) for i in range(n)]
    for j in range(9):
        col = edge(n)
        L = [[v+col[i]*col[j] for j,v in enumerate(row)] for i,row in enumerate(L)]
    s = rng.randint(1,4)
    m = rng.randint(2,6)
    S = [edge(3) for _ in range(s)]
    # Replace endpoint 3 by the actual ground, indexed n.
    for col in S:
        col[3] = 0.
    G = [edge(n) for _ in range(m)]
    A = S+G
    Q = product(product(A,inverse(L)),transpose(A))
    U,V,E = [r[:s] for r in Q[:s]],[r[s:] for r in Q[:s]],[r[s:] for r in Q[s:]]
    a = [rng.uniform(.15,.85) for _ in range(m)]
    H = list(map(hess,a))
    R = plusdiag(E,H)
    B = product(inverse(R),transpose(V))
    C = [sub(x,y) for x,y in zip(U,product(V,B))]
    K = [[v+sum(w[i]*w[j]/h for w,h in zip(G,H)) for j,v in enumerate(row)]
         for i,row in enumerate(L)]
    Ki = inverse(K)
    schur = inverse([r[:3] for r in Ki[:3]])
    cols = [w[:3] for w in S]
    check = product(product(cols,inverse(schur)),transpose(cols))
    assert max(abs(x-y) for row,r in zip(C,check) for x,y in zip(row,r))<1e-10
    # Scale the Schur graph by 32/33. Retain this bias at every iteration.
    approx = [[x*33/32 for x in r] for r in check]
    exact = [rng.uniform(.1,.9) for _ in range(s)]
    goal = [u+rng.uniform(-.4,.4) for u in a]
    costs = sub([-grad(z) for z in exact]+[-clipped(g,t) for g,t in zip(goal,a)],
                mv(Q,exact+goal))

    def distance(z,g):
        x = sub(z,exact)
        return sqrt(max(sum(v*v*h for v,h in zip(sub(g,goal),H)),
                        sum(v*(v+w) for v,w in zip(x,mv(C,x)))))

    z,g = [.5]*s,a
    err = distance(z,g)
    for j in range(13):
        b = [c+clipped(x,t)-h*x for x,t,h,c in zip(g,a,H,costs[s:])]
        d = sub(costs[:s],mv(transpose(B),b))
        d = sub(d,sub(mv(approx,z),mv(C,z)))
        z = inner(approx,d)
        g = sub([-x for x in solve(R,b)],mv(B,z))
        now = distance(z,g)
        assert now<=err/5+1e-11
        err = now
    assert err<1e-9
    return max(map(abs,sub(mv(approx,exact),mv(C,exact))))>1e-5


if __name__=='__main__':
    rng = Random(51108)
    biased = sum(check_instance(rng) for _ in range(200))
    assert biased>190
    print('Schur comparisons, contractions, uncorrected residuals above 1e-5',
          200,2600,biased)
