"""Exact principal block insertion and arbitrary reused measurements."""
from fractions import Fraction as Q
from random import Random
from random_curve import projection


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def exercise(rng):
    n = rng.randrange(2,5)
    h = [(i,(i+1)%n,1) for i in range(n)]
    h += [(*rng.sample(range(n),2),1) for _ in range(5)]
    m = len(h)
    H = [Q(rng.randint(1,17)) for _ in h]
    c = [Q(rng.randint(-4,4)) for _ in h]
    v0 = projection(n,h,H,c)
    M = [projection(n,h,H,[Q(j==i) for j in range(m)]) for i in range(m)]
    B = [Q(rng.randint(-30,30),rng.randint(1,5)) for _ in h]
    BM = [dot(B,row) for row in M]
    A,S,p = [],[],[]
    F = H[:]
    t = Q(0)
    x = [Q(0)]*m
    for i in rng.sample(range(m),m):
        d = [F[j]-H[j] for j in S]
        w = [M[i][j]-dot(row,[z*M[i][k] for k,z in zip(S,d)]) for j,row in zip(S,A)]
        diag = M[i][i]-dot(w,[z*M[i][k] for k,z in zip(S,d)])
        A = [row+[u] for row,u in zip(A,w)]+[w+[diag]]
        S.append(i)
        p.append(Q(0))
        col = projection(n,h,F,[Q(i==j) for j in range(m)])
        assert A[-1]==[col[k] for k in S]
        # A monitor can enter without a change of curvature.
        change = (rng.choice((Q(1,4),Q(1),Q(3)))-1)*H[i]
        F[i] += change
        coeff = change/(1+change*diag)
        A = [[a-coeff*u*v for a,v in zip(row,A[-1])] for row,u in zip(A,A[-1])]
        v = projection(n,h,F,c)
        dv = [(F[j]-H[j])*v[j] for j in S]
        assert [v[j] for j in S]==[v0[j]-dot(row,[(F[k]-H[k])*v0[k] for k in S])
                                    for j,row in zip(S,A)]
        for delta in (Q(0),Q(1,8),Q(55)):
            trial = [y+delta*u for y,u in zip(x,v)]
            lhs = sum(B[j]*y for j,y in enumerate(trial) if j not in S)
            rhs = (t+delta)*dot(B,v0)+sum(BM[j]*(a-delta*z)-B[j]*trial[j]
                                               for j,a,z in zip(S,p,dv))
            assert lhs==rhs
        step = Q(rng.randrange(1,15),16)
        p = [a-step*z for a,z in zip(p,dv)]
        t += step
        x = [y+step*u for y,u in zip(x,v)]
        assert x==[t*v0[j]+dot([M[j][k] for k in S],p) for j in range(m)]
    return m


def direction():
    for i in range(1,81):
        gap = Q(1,2**i)
        motion = Q(1,2)
        assert motion<1 and motion/gap==2**(i-1)
        assert min(gap,Q(1))<=motion
    print('one-sided nearest gap, largest unmasked displacement ratio',motion/gap)


if __name__=='__main__':
    rng = Random(3294)
    print('exact inserts, reused signed measurements',sum(exercise(rng) for _ in range(64)))
    direction()
