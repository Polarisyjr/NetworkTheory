"""Signed local spaces, threshold extraction and approximation in exact arithmetic."""
from fractions import Fraction as F
from itertools import combinations,product
from random import Random


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def projector(columns):
    # An orthogonal basis without taking square roots.
    basis = []
    for v in columns:
        u = list(map(F,v))
        for q,norm in basis:
            a = dot(q,u)/norm
            u = [x-a*z for x,z in zip(u,q)]
        length = dot(u,u)
        if length:
            basis.append((u,length))
    size = len(columns[0])
    P = [[sum(q[i]*q[j]/d for q,d in basis) for j in range(size)] for i in range(size)]
    assert sum(P[i][i] for i in range(size))==len(basis)
    assert all([dot(row,v) for row in P]==v for v in columns)
    return P


def integral(scores):
    lo = area = 0
    for hi in sorted(set(scores)):
        area += (hi-lo)*sum(x>=hi for x in scores)
        lo = hi
    return area


def trial(seed):
    rng = Random(seed)
    n = 3
    d = 2*n
    dest = [[rng.randrange(n) for _ in range(d)] for i in range(5)]
    spans = ((0,2),(2,3),(3,4))
    def adjacent(i,j):
        return dest[0][i]==j//2
    labels = [[(i,j) for i,j in product(range(d),repeat=2) if adjacent(i,j)],
              [(i,) for i in range(d)],[(i,) for i in range(d)]]
    phi = []
    proj = []
    for group in labels:
        row0 = [rng.randrange(-1,2) for r in group]
        row1 = [rng.randrange(-2,3) for r in group]
        row2 = [2*x-3*y for x,y in zip(row0,row1)]
        # Make a dependent feature and its negative.
        features = [row0,row1,row2,[-x for x in row2]]
        phi.append({key:row for key,row in zip(group,zip(*features))})
        proj.append(projector(features))
    score = [{u:P[i][i] for i,u in enumerate(group)} for P,group in zip(proj,labels)]
    signs = [[rng.randrange(-2,3) for j in range(4)] for i in range(d)]
    clean,approx = {},{}
    loops = []
    for word in product(range(d),repeat=5):
        x,y,z = [table.get(word[i:j],(0,0,0,0)) for (i,j),table in zip(spans,phi)]
        coeff = sum(a*b*c*t for a,b,c,t in zip(x,y,z,signs[word[-1]]))
        clean[word] = 10*coeff
        approx[word] = 10*coeff+rng.randrange(-1,2)
        if all(dest[j][word[j]]==word[(j+1)%5]//2 for j in range(5)):
            loops.append(word)
    exact_energy = sum(x*x for x in clean.values())
    noisy_energy = sum(x*x for x in approx.values())
    residuals = []
    for (l,r),group,P in zip(spans,labels,proj):
        residual = 0
        # Each outside column is used regardless of endpoint compatibility.
        for other in product(range(d),repeat=5-(r-l)):
            rows = [other[:l]+u+other[l:] for u in group]
            values = [approx[row] for row in rows]
            residual += sum((v-dot(x,values))**2 for v,x in zip(values,P))
        residuals.append(residual)
    def disjoint(C):
        return all(len(set(col))==len(C) for col in zip(*C))
    def weights(w):
        return [z[w[l:r]] for z,(l,r) in zip(score,spans)]
    tests = 0
    for j in (1,2,3):
        for S in combinations(loops,j):
            if not disjoint(S):
                continue
            scores = [weights(w) for w in S]
            for column in zip(*scores):
                assert all(v or not clean[w] for w,v in zip(S,column))
                assert sum(clean[w]**2/v for w,v in zip(S,column) if v)<=exact_energy
            mass = integral([min(row) for row in scores])
            assert mass==sum(min(row) for row in scores)
            assert sum(abs(clean[w]) for w in S)**2<=len(spans)*mass*exact_energy
            a = len(spans)*mass*noisy_energy
            b = len(S)*sum(residuals)
            diff = sum(abs(approx[w]) for w in S)**2-a-b
            assert diff<=0 or diff*diff<=4*a*b
            tests += 1
    return tests,len(loops)


def free_matching():
    # Both layers have one edge for each ordered pair. A constant column
    # projects onto a one-dimensional subspace on the four possible rows.
    P = projector([[1]*4,[-1]*4])
    closed = [(i,j) for i,j in product(range(4),repeat=2) if i%2==j//2 and j%2==i//2]
    assert len({x for x,y in closed})==len({y for x,y in closed})==4
    lhs = sum(1/P[i][i] for i,j in closed)
    assert len(closed)<lhs==16
    print('closed-only and full energy',len(closed),int(lhs))


if __name__=='__main__':
    counts = [trial(i) for i in range(3)]
    print('disjoint families and closed paths',counts)
    free_matching()
