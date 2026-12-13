"""Exact Boolean products from the fixed -c load and monotone small diagonal changes."""
from itertools import product
from random import Random
from fractions import Fraction as Q
from random_curve import lift,parameters,projection


def check(A,stream):
    n = len(A)
    G = 1024*n*n
    ground = 2*n
    s,t = ground,2*n+1
    pairs = []
    for i,row in enumerate(A):
        for j,one in enumerate(row):
            if one:
                pairs.append((i,n+j,G))
    base = len(pairs)
    for v in range(2*n):
        pairs.extend([(v,ground,n)]*n)
    g,H = [],[]
    for i,j,w in pairs:
        g.extend([(i,j,1),(j,i,1)])
        H.extend([Q(w),Q(w)])
    g.append((s,t,1))
    H.append(Q(1))
    h,c = lift(g,s,t)
    H = (H+[Q(1)])*2
    P,_,_ = parameters(len(g),len(g))
    eta = Q(1,64*P+1)
    scale = eta/(2*n*n*G)
    prev = [0]*n
    touched = set()
    queries = set()
    for k,v in enumerate(stream):
        for j,z in enumerate(v):
            if z==prev[j]:
                continue
            e = len(g)+1+2*(base+n*(n+j)+k)+int(z==0)
            assert e not in touched and c[e]==2 and H[e]==n
            touched.add(e)
            H[e] /= 1-eta
        y = projection(t+1,h,H,[-z for z in c])
        for i,row in enumerate(A):
            e = 2*(base+n*i+k)
            assert e not in queries and c[e]==0
            queries.add(e)
            active = any(x and z for x,z in zip(row,v))
            assert (y[e]>scale/2)==active
            assert y[e]>=scale*Q(7,8) if active else abs(y[e])<=scale/8
            assert (y[e]**2/2-Q(1,1<<(60*P))>scale**2/4 if active
                    else 2*y[e]**2+Q(1,1<<(60*P))<scale**2/4)
        prev = v
    return len(touched),len(queries)


if __name__=='__main__':
    rng = Random(441)
    rows = list(product((0,1),repeat=2))
    runs = [check(A,V) for A in product(rows,repeat=2) for V in product(rows,repeat=2)]
    print('all order two matrices and streams',len(runs),*map(sum,zip(*runs)))
    runs = []
    for n in (3,4,6,8):
        for _ in range(6):
            def bits():
                return [[rng.randrange(2) for _ in range(n)] for _ in range(n)]
            runs.append(check(bits(),bits()))
    print('larger streams, changes, distinct output queries',len(runs),*map(sum,zip(*runs)))
