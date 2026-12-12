"""Exact checks of propagation and the two distinct comparison matrices."""
from random import Random
from random_curve import Q,projection


def inverse_column(A,b):
    a = [list(row)+[z] for row,z in zip(A,b)]
    for j,row in enumerate(a):
        pivot = row[j]
        assert pivot>0
        a[j] = [z/pivot for z in row]
        for i,v in enumerate(a):
            if i!=j:
                a[i] = [x-v[j]*y for x,y in zip(v,a[j])]
    return [r[-1] for r in a]


def resolvent(A,b,gamma):
    return inverse_column([[int(i==j)-gamma*x for j,x in enumerate(row)]
                           for i,row in enumerate(A)],b)


def check(rng,activate):
    n = rng.randint(2,5)
    edges = [(i,(i+1)%n,1) for i in range(n)]
    edges += [(*rng.sample(range(n),2),1) for _ in range(rng.randint(1,4))]
    m = len(edges)
    indices = range(m)
    unit = lambda j: [Q(int(i==j)) for i in indices]
    e = rng.randrange(m)
    r = [Q(rng.randint(1,6)) for _ in indices]
    H = [z*z for z in r]

    def solve(A,b):
        return projection(n,edges,A,b)

    # |Q| is symmetric. Use square roots chosen rationally.
    M = [[abs(r[j]*x*r[i]) for i,x in enumerate(solve(H,unit(j)))] for j in indices]
    gamma = Q(1,32*n)
    C = [resolvent(M,row,gamma) for row in M]
    S = resolvent(C,M[e],gamma)
    q = gamma/8
    on = H[:]
    on[e] *= 1+q
    start = on if activate else H
    a,b = solve(H,unit(e)),solve(on,unit(e))
    ye = r[e]*a[e]
    assert ye>0
    initial = [(y-x)/ye for x,y in zip(a,b)]
    assert [abs(w*z) for w,z in zip(r,initial)]==[q*x/(1+q*M[e][e]) for x in M[e]]

    def move(A,F,z):
        return solve(F,[w*x for w,x in zip(A,z)])

    z = initial
    total = [abs(w*x) for w,x in zip(r,z)]
    A = start
    for step in range(6):
        i = rng.randrange(m)
        F = A[:]
        F[i] += rng.choice((-1,1))*q*H[i]
        z1 = move(A,F,z)
        assert z1==move(start,F,initial)
        delta = F[i]-A[i]
        assert z1==[x-delta*z[i]*p for x,p in zip(z,solve(F,unit(i)))]
        total = [s+w*abs(y-x) for s,w,x,y in zip(total,r,z,z1)]
        assert all(s<=q*c for s,c in zip(total,S))
        z,A = z1,F
    far = [w*Q(2)**rng.randint(-15,15) for w in H]
    z = move(A,far,z)
    F = [w*(1+gamma*rng.choice([-1,0,1])) for w in H]
    z = move(far,F,z)
    assert z==move(start,F,initial)
    assert all(abs(w*x)<=q*c for w,x,c in zip(r,z,C[e]))


if __name__=='__main__':
    rng = Random(5382)
    for j in range(120):
        check(rng,j%2==0)
    print('rational propagation cases, local steps, excursions',120,720,120)
