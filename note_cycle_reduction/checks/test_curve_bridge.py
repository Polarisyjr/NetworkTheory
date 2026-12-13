"""All-pairs conditional second moments of a lazy walk, in integer arithmetic."""
from fractions import Fraction as F
from math import gcd
from curve_grid import cube
from curve_skew import tree_columns
from test_curve_catalog import positive


def cycles(n,edges):
    parent = list(range(n))
    def root(i):
        while parent[i]!=i:
            i = parent[i]
        return i
    tree = set()
    for i,(u,v,_) in enumerate(edges):
        a,b = root(u),root(v)
        if a!=b:
            tree.add(i)
            parent[a] = b
    return [c for i,c in enumerate(tree_columns(n,edges,tree)) if i not in tree]


def test(n,edges):
    m = len(edges)
    basis = cycles(n,edges)
    r = len(basis)
    # The columns in basis need not be orthogonal.
    gram = [[sum(a.get(e,0)*x for e,x in b.items()) for b in basis] for a in basis]
    steps = [[] for _ in range(n)]
    for e,(u,v,_) in enumerate(edges):
        a = [col.get(e,0) for col in basis]
        steps[u].append((v,a))
        steps[v].append((u,[-x for x in a]))
    deg = list(map(len,steps))
    for adj in steps:
        assert all(sum(v)==0 for v in zip(*(a for _,a in adj)))
    den = 1
    for d in deg:
        den = den*d//gcd(den,d)
    mat = [[den*int(i==j) for i in range(n)] for j in range(n)]
    for i,row in enumerate(steps):
        for j,a in row:
            mat[i][j] += den//deg[i]
    W = 2*den
    powmat = mat
    t = 1
    while not all(deg[y]*W**t<=4*m*powmat[x][y]<=3*deg[y]*W**t
                  for x in range(n) for y in range(n)):
        powmat = [[sum(a*b for a,b in zip(row,col)) for col in zip(*mat)]
                  for row in powmat]
        t += 1
    length = 3*t
    for start in range(n):
        count = [int(i==start) for i in range(n)]
        mean = [[0]*r for _ in range(n)]
        second = [[[0]*r for _ in range(r)] for v in range(n)]
        for step in range(length):
            mass = [x*den for x in count]
            first = [[x*den for x in row] for row in mean]
            cov = [[[x*den for x in row] for row in block] for block in second]
            for u,row in enumerate(steps):
                k = den//deg[u]
                for v,a in row:
                    mass[v] += k*count[u]
                    for i,x in enumerate(a):
                        first[v][i] += k*(mean[u][i]+x*count[u])
                        for j,y in enumerate(a):
                            cov[v][i][j] += k*(second[u][i][j]+x*mean[u][j]+
                                               y*mean[u][i]+x*y*count[u])
            count,mean,second = mass,first,cov
        assert sum(count)==W**length
        for c,vec,block in zip(count,mean,second):
            positive([[F(c*block[i][j]-vec[i]*vec[j],c*c)-F(t*gram[i][j],12*m)
                       for j in range(r)] for i in range(r)])
    print('vertices edges rank mix length endpoint_pairs',n,m,r,t,length,n*n)


if __name__=='__main__':
    test(3,[(0,1,1),(0,1,1),(1,2,1),(2,0,1)])
    test(*cube(3,126,True))
