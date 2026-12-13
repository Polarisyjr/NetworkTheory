"""Exact finite checks of the endpoint coefficient and normalization arguments."""
from fractions import Fraction as Q
from itertools import product,combinations
from random import Random


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def gram(X):
    return [[dot(x,y) for y in X] for x in X]


def stats(X):
    S = gram(X)
    return sum(sum(a*a for a in row) for row in S),sum(S[i][i] for i in range(len(X)))**2


def moments():
    n,p = 3,2
    count = n**(p*n)
    for X in ([[int(i==j)*n-1 for j in range(n)] for i in range(n)],
              [[2,-3,1],[-1,1,0],[3,2,-5]],[[2,-1,-1]]):
        cols = list(zip(*X))*p
        G,F2 = stats(X)
        sG = sF = 0
        for labels in product(range(n),repeat=len(cols)):
            Y = [[0]*n for _ in X]
            for j,v in zip(labels,cols):
                for i,a in enumerate(v):
                    Y[i][j] += a
            g,f = stats(Y)
            sG += g
            sF += f
        u = Q(1,n)
        for exact,base,is_gram in ((sG,G,True),(sF,F2,False)):
            var = 0
            for x,y in combinations(cols,2):
                var += (2*dot(x,x)*dot(y,y)+2*dot(x,y)**2 if is_gram
                        else 4*dot(x,y)**2)
            assert Q(exact,count)==p*p*(1-u)**2*base+u*(1-u)*var
            assert Q(exact,count)<=p*p*(base+2*u*F2)
    print('bucket assignments per matrix',count,'matrices',3)


def paths():
    rng = Random(59)
    n = 7
    for k in range(2,8):
        for _ in range(8):
            layers = [[[rng.randrange(n) for _ in range(2)] for i in range(n)] for j in range(k)]
            M = [[int(i==j) for j in range(n)] for i in range(n)]
            for layer in layers:
                after = [[0]*n for i in range(n)]
                for i,j in product(range(n),repeat=2):
                    for v in layer[j]:
                        after[i][v] += M[i][j]
                M = after
            x,y = [[[rng.randint(-4,4) for _ in range(2)] for i in range(n)] for side in range(2)]
            U = [[dot(u,v) for v in y] for u in x]
            signal = energy = 0
            for i in range(n):
                for bits in product(range(2),repeat=k):
                    j = i
                    for layer,b in zip(layers,bits):
                        j = layer[j][b]
                    energy += U[i][j]**2
                    signal += (j==i)*abs(U[i][i])
            assert signal==sum(M[i][i]*abs(U[i][i]) for i in range(n))
            assert energy==sum(M[i][j]*U[i][j]**2 for i,j in product(range(n),repeat=2))
    print('endpoint path expansions',48)


# Symmetric two by two matrices (a,b,c).
def scatter(Y,lam=0):
    return lam+sum(x*x for x,y in Y),sum(x*y for x,y in Y),lam+sum(y*y for x,y in Y)


def det(T):
    a,b,c = T
    return a*c-b*b


def quad(T,x):
    a,b,c = T
    u,v = x
    return a*u*u+2*b*u*v+c*v*v


def leverage(T,y):
    a,b,c = T
    return Q(quad((c,-b,a),y),det(T))


def normalize():
    lam = Q(1,8)
    Y = [(1,0),(0,1)]*16+[(2**70,3),(1,2**100)]
    removed = 0
    while True:
        T = scatter(Y,lam)
        scores = [leverage(T,y) for y in Y]
        if max(scores)<=Q(1,4):
            break
        Y.pop(scores.index(max(scores)))
        assert det(scatter(Y,lam))==det(T)*(1-max(scores))
        removed += 1
    assert removed==2 and sum(scores)<=2
    for x in product(range(-2,3),repeat=2):
        assert sum(dot(x,y)**2 for y in Y)==quad(T,x)-lam*dot(x,x)

    # A rotated and rescaled frame with extremely different column scales.
    frame = [(1,2),(-2,1),(2,1),(-1,2)]*8
    s = len(frame)
    b = [2**(13*((7*i)%s)) for i in range(s)]
    Y = [(Q(u,h),Q(v,h)) for (u,v),h in zip(frame,b)]
    T = scatter(frame)
    assert all(leverage(T,y)==Q(2,s) for y in frame)
    order = sorted(range(s),key=b.__getitem__)
    D,R = order[:-s//4],order[-s//4:]
    for i in R:
        x = frame[i]
        assert Q(dot(x,frame[i]),b[i])==dot(x,Y[i])
        for j in D:
            assert abs(Q(dot(x,frame[j]),b[i]))<=abs(dot(x,Y[j]))
        assert 2*sum(dot(x,frame[j])**2 for j in D)>=quad(T,x)
    print('ridge deletions',removed,'balanced rows',len(R),'remaining columns',len(D))


if __name__=='__main__':
    moments()
    paths()
    normalize()
