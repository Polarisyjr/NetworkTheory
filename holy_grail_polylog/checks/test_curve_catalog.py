"""Exact certificates for a fixed-metric cycle/cut catalog on small grids."""
from collections import Counter
from fractions import Fraction as F
from random import Random
from curve_grid import cube
from curve_skew import tree_columns
from curve_slices import add,identity,transpose


def outer(M,a,b,w):
    for i,x in a.items():
        for j,y in b.items():
            M[i][j] += w*x*y


def blank(q):
    return [[F(0)]*q for i in range(q)]


def positive(M):
    assert transpose(M)==M
    # Lower bound in PSD order. Each row of the rounding error has
    # absolute sum <= n/scale. This keeps elimination denominators small.
    scale = 1<<32
    M = [[F(int(x*scale)-(len(M) if i==j else 0),scale)
          for j,x in enumerate(row)] for i,row in enumerate(M)]
    for i,row in enumerate(M):
        assert row[i]>0
        for j in range(i+1,len(M)):
            if M[j][i]:
                r = M[j][i]/row[i]
                for k in range(i+1,len(M)):
                    M[j][k] -= r*row[k]


def sample(rng,weights,count):
    # Rational prefix thresholds, midpoint quantiles with a common random shift.
    # This is only used to find test candidates. The PSD checks stand alone.
    from bisect import bisect_right
    from itertools import accumulate
    prefix = list(accumulate(weights))
    total = prefix[-1]
    phase = F(rng.randrange(1024),1024)
    return Counter(bisect_right(prefix,total*(j+phase)/count) for j in range(count))


def test(seed,powers,rate,expect_negative=False):
    n,edges = cube(3,seed,True)
    q = len(edges)
    rng = Random(seed)
    d = [F(2)**rng.randint(-powers,powers) for _ in edges]
    trees = []
    for _ in range(12):
        parent = list(range(n))
        def root(i):
            while parent[i]!=i:
                i = parent[i]
            return i
        T = set()
        for e in rng.sample(range(q),q):
            u,v,_ = edges[e]
            if root(u)!=root(v):
                parent[root(u)] = root(v)
                T.add(e)
        trees.append(T)
    A = blank(q)
    cols = []
    for T in trees:
        for i,p in enumerate(tree_columns(n,edges,T)):
            x = {j:b*(d[i]/d[j] if i in T else d[j]/d[i]) for j,b in p.items()}
            for j,b in x.items():
                A[j][i] += abs(b)/len(trees)
            cols.append((x,i in T))
    assert A==transpose(A)
    # A rounded positive majorant supplies a rational Schur certificate.
    v = [F(1)]*q
    for step in range(4):
        v = [sum(w*y for w,y in zip(row,v)) for row in A]
        v = [F(1<<max(0,int(128*y/max(v)).bit_length())) for y in v]
    K = max(sum(x*y for x,y in zip(row,v))/v[i] for i,row in enumerate(A))+1
    rates = [v[t%q]/(len(trees)*sum(v[j]*abs(x) for j,x in c.items()))
             for t,(c,cut) in enumerate(cols)]
    sq = [sum(x*x for x in c.values()) for c,cut in cols]
    one = [sum(map(abs,c.values())) for c,cut in cols]
    t1 = [r*s for r,s in zip(rates,sq)]
    assert sum(r*s*s for r,s in zip(rates,one))<=K*q
    # First thin whole directions, retaining their outer products.
    m1 = 4*q
    keep = sample(rng,t1,m1)
    lam = {t:num*sum(t1)/(m1*sq[t]) for t,num in keep.items()}
    M = blank(q)
    G = blank(q)
    for t,r in lam.items():
        c,cut = cols[t]
        outer(M,c,c,r)
        a = {j:abs(x) for j,x in c.items()}
        outer(G,a,a,r)
    positive(add(M,identity(q),-1/(2*K)))
    positive(add(identity(q),G,-1/(2*K)))
    # Now thin individual input entries. Verify both signed and unsigned forms.
    keys = [(t,i) for t in lam for i in cols[t][0]]
    h = {}
    load = [F(0)]*q
    for t in lam:
        h[t] = 1
        while h[t]**2<sq[t]:
            h[t] *= 2
        assert sq[t]<=h[t]**2<=4*sq[t]
        for i,x in cols[t][0].items():
            load[i] += lam[t]*h[t]*abs(x)
    assert sum(x*x for x in load)<=16*K*K*q
    size = [one[t]+h[t]*load[i]/(2*K) for t,i in keys]
    t2 = [lam[t]*b*abs(cols[t][0][i]) for (t,i),b in zip(keys,size)]
    assert sum(t2)<=10*K*q
    diag = [F(0)]*q
    for (t,i),b in zip(keys,size):
        diag[i] += lam[t]*sq[t]*abs(cols[t][0][i])/b
    assert max(diag)<=2*K
    m2 = rate*q
    pairs = sample(rng,t2,m2)
    total = sum(t2)
    mat = [blank(q),blank(q)]
    bound = blank(q)
    for k,num in pairs.items():
        t,i = keys[k]
        c,cut = cols[t]
        r = num*total/(m2*size[k])
        outer(mat[cut],c,{i:1 if c[i]>0 else -1},r)
        outer(bound,{j:abs(x) for j,x in c.items()},{i:1},r)
    sym = add(bound,transpose(bound))
    positive(add(identity(q),sym,-1/(8*K)))
    for a,drift in enumerate(([F(1)]*q,[F(2)**rng.randint(-1,1) for _ in edges])):
        M = blank(q)
        for i in range(q):
            for j in range(q):
                t = drift[i]*drift[j]
                M[i][j] = t*mat[0][i][j]+mat[1][i][j]/t
        S = add(M,transpose(M))
        if expect_negative:
            target = S
            try:
                positive(target)
            except AssertionError:
                # A lower certificate failed. Check the opposite direction
                # using an upper matrix and an explicitly negative pivot.
                Q = [[F(int(x*(1<<32))+(q if i==j else 0),1<<32)
                      for j,x in enumerate(row)] for i,row in enumerate(target)]
                for i,row in enumerate(Q):
                    if row[i]<0:
                        print('negative pivot at rate drift index',rate,a,i)
                        return
                    assert row[i]>0
                    for j in range(i+1,len(Q)):
                        r = Q[j][i]/row[i]
                        for k in range(i+1,len(Q)):
                            Q[j][k] -= r*row[k]
                raise AssertionError
        else:
            positive(add(S,identity(q),-1/(16*K)))
    assert not expect_negative
    print('edges exponent columns sampled support contacts',q,powers,len(cols),
          len(keep),len(keys),len(pairs))


if __name__=='__main__':
    for p in (0,1):
        test(126,p,16)
    test(126,2,16,expect_negative=True)
    test(126,2,64)
