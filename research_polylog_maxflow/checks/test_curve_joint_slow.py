"""An exact spectral residual on wired cubical subgraphs with weak bridges."""
from fractions import Fraction as F
from random import Random
from random_curve import projection


def graph(k):
    # k adjacent longitudinal interfaces, each a single weak edge.
    # One 2x2 square in each interior slice. Terminal faces contracted.
    edges = []
    for j in range(k+1):
        a = 2+4*j
        edges.extend((a+i,a+(i+1)%4,1) for i in range(4))
        if j==0:
            edges.extend((0,a+i,1) for i in range(4))
        if j==k:
            edges.extend((a+i,1,1) for i in range(4))
        if j:
            edges.append((a-4,a,1))
    return 2+4*(k+1),edges


def mul(A,B):
    cols = list(zip(*B))
    return [[sum(a*b for a,b in zip(row,col)) for col in cols] for row in A]


def test(k,t):
    n,edges = graph(k)
    rng = Random(77+k)
    m = len(edges)
    d = 2**10
    z = [1 if abs(u-v)==4 and min(u,v)>=2 else d for u,v,_ in edges]
    assert z.count(1)==k
    # B=Z D^T D Z/(8*d^2). All vertices have weighted degree <=4.
    D = [[(int(x==a)-int(x==b))*c for (a,b,_),c in zip(edges,z)] for x in range(n)]
    B = mul(list(zip(*D)),D)
    den = 8*d*d
    I = [[int(i==j) for j in range(m)] for i in range(m)]
    M = [[den*e-b for e,b in zip(row,br)] for row,br in zip(I,B)]
    power = M
    for _ in range(t.bit_length()-1):
        power = mul(power,power)
    assert t==1<<(t.bit_length()-1)
    # Y=B (I-B)^t Omega, omitting a common denominator.
    Y = mul(mul(B,power),[[rng.choice((-1,1)) for _ in range(k)] for _ in range(m)])
    H = mul(list(zip(*Y)),Y)
    if k==1:
        adj,det = [[1]],H[0][0]
    else:
        (a,b),(c,d0) = H
        adj,det = [[d0,-b],[-c,a]],a*d0-b*c
    assert det>0
    P = mul(mul(Y,adj),list(zip(*Y)))
    T = mul(mul(P,power),P)
    # P (I-B)^t P on the exact span, compared to the true cut projector.
    w = [F(d,a)**2 for a in z]
    before = after = 0
    for i in range(m):
        q = projection(n,edges,w,[F(d*e,a) for e,a in zip(I[i],z)])
        for j in range(m):
            rem = F(power[i][j],den**t)-F(d,z[j])*q[j]
            before += rem*rem
            # With an orthogonal P, the error squared is obtained below by
            # subtracting the Frobenius inner product with P (I-B)^t P.
            after += T[i][j]*power[i][j]
    after = before-F(after,det**2*den**(2*t))
    assert before>F(99*k,100) and 0<=after<F(1,2**30)
    print('interfaces edges length squared_error_below',k,m,t,'2^-30')


if __name__=='__main__':
    test(1,256)
    test(2,256)
