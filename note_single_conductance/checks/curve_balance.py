"""Small exact electrical matrices. Rounded iteration is a heuristic only."""
from fractions import Fraction as F
from random_curve import projection


def matrices(n,edges,u,v):
    m = len(edges)
    s = [F(a,b) for a,b in zip(v,u)]
    r = [t*t for t in s]
    J = []
    for i in range(m):
        q = projection(n,edges,r,[s[i]*(i==k) for k in range(m)])
        J.append([int(i==k)-s[k]*q[k] for k in range(m)])
    # Above list is column major. The symmetrized projector is symmetric.
    assert all(row==list(col) for row,col in zip(J,zip(*J)))
    R = [[a*v[j]/v[i] for j,a in enumerate(row)] for i,row in enumerate(J)]
    return J,R


def load(R):
    return [sum(map(abs,row)) for row in R]


def iterate(n,edges,u,K,rounds=8,den=256):
    v = [F(1)]*len(edges)
    for _ in range(rounds):
        J,R = matrices(n,edges,u,v)
        g = load(R)
        yield v,J,R,g
        if max(g)<=K:
            return
        # F(v) = 1 + |J(v)| v/K. No convergence assumption.
        v = [1+F(round(z*t*den/K),den) for z,t in zip(g,v)]
