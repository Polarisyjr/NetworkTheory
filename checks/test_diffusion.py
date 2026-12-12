"""Exact small-graph replay for M106. Stop early with the full matrix certificate."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
from unit_prune import Prune
from test_unit_prune import ratio


def variance(A,R):
    n = len(A)
    return sum(sum(A[i][j]**2 for i in R)-F(sum(A[i][j] for i in R)**2,len(R))
               for j in range(n))


def run(rng,n,edges,d,psi):
    A = [[int(i==j) for j in range(n)] for i in range(n)]
    R = set(range(n))
    scale = 1
    cuts = steps = 0
    phi = variance(A,R)
    for turn in range(400):
        if phi*16<=scale**2:
            break
        g = [rng.choice([-1,1]) for _ in range(n)]
        x = {i:sum(v*w for v,w in zip(A[i],g)) for i in R}
        z = {i:len(R)*v-sum(x.values()) for i,v in x.items()}
        Z = sum(v*v for v in z.values())
        E = [(i,j) for i,j in edges if i in R and j in R]
        p = sum((z[i]-z[j])**2 for i,j in E)
        old = phi
        if p*128>=psi**2*d*Z:
            B = [[2*d*v for v in row] for row in A]
            energy = 0
            for i,j in E:
                for k in range(n):
                    v = A[i][k]-A[j][k]
                    B[i][k] -= v
                    B[j][k] += v
                    energy += v*v
            A = B
            scale *= 2*d
            phi = variance(A,R)
            assert phi+2*d*energy<=(2*d)**2*old
            steps += 1
        else:
            u = max(({i:max(0,v*s)**2 for i,v in z.items()} for s in [1,-1]),
                    key=lambda b:sum(b.values()))
            for t in sorted(set(u.values())):
                if 8*len(R)*t<Z:
                    continue
                S = {i for i in R if u[i]>=t}
                if sum((i in S)!=(j in S) for i,j in E)<=psi*d*len(S):
                    break
            else:
                raise AssertionError('sweep failed')
            assert S and 9*len(S)<=8*len(R) and 4*sum(u[i] for i in S)>=Z
            removed = sum(F((len(R)*A[i][j]-sum(A[k][j] for k in R))**2,len(R)**2)
                          for i in S for j in range(n))
            R -= S
            phi = variance(A,R)
            assert phi+removed<=old
            cuts += 1
        assert all(sum(row)==scale for row in A) and all(sum(c)==scale for c in zip(*A))
    else:
        raise AssertionError('round cap')
    T = max(1,steps)
    for k in range(1,len(R)//2+1):
        for S in combinations(R,k):
            D = sum((i in S)!=(j in S) for i,j in edges)
            assert 2*T*D>=k*d
    assert sum((i in R)!=(j in R) for i,j in edges)<=psi*d*(n-len(R))
    return cuts,steps


def trim():
    # The initial near-expansion condition counts edges to an outside vertex.
    # A pendant vertex has two lost ports and one internal edge, so it must go.
    E = list(combinations(range(6),2))+[(5,6)]
    d = [8]*7
    ext = [0]*6+[2]
    b = 32
    for k in range(1,4):
        for S in combinations(range(7),k):
            lost = sum(ext[i] for i in S)
            width = sum((i in S)!=(j in S) for i,j in E)
            assert b*(width+lost)>=4*k*8
    p = Prune(d,E,b,ext)
    p.audit()
    assert 6 not in p.live and len(p.live)>3
    assert 8*ratio(p.live,[E[i] for i in p.arcs],d)>=F(12,b)
    assert sum(p.q[v] for v in p.live)<=b*sum(ext)
    return p.removed


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(106)
    cuts = steps = 0
    for n in range(4,11):
        for _ in range(7):
            g = rng.randrange(2,n)
            E = [(i,j) for i,j in combinations(range(n),2)
                 if (i<g)==(j<g) and rng.randrange(5)]
            a,b = run(rng,n,E,16,F(1,2))
            cuts += a
            steps += b
    assert cuts and steps
    print('49 exact projection trials, sweeps, averages, trim volume',cuts,steps,trim())
