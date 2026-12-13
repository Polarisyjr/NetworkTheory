"""Exact conditioning, transcript identities and adaptive batch weights."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations,product
from random import Random


def embed(n=4):
    pairs = list(product(range(n),repeat=2))
    for bits in product(range(2),repeat=2):
        a,b = bits
        raw = Counter((t if a else x,t if b else y)
                      for x,y,t in permutations(range(n),3))
        for x,y in pairs:
            assert F(raw[x,y],sum(raw.values()))==(
                F(x==y,n) if a*b else F(x!=y,n*(n-1)))
    # Two independently pre-set positions, then force position zero when it was not pre-set.
    null = Counter()
    planted = Counter()
    for p,q in product(pairs,repeat=2):
        for i,j in product(range(2),repeat=2):
            def mass(pair,pre):
                x,y = pair
                return F(x==y,n*n) if pre else F(x!=y,n*n)
            null[p,q] += mass(p,i)*mass(q,j)
            if not i:
                planted[p,q] += F(n-1,n)*F(p[0]==p[1],n)*mass(q,j)
        assert null[p,q]==F(1,n**4)
        assert planted[p,q]==(n-1)*(p[0]==p[1])*null[p,q]
    print('null and planted masses',sum(null.values()),sum(planted.values()))


def protocol(a,b):
    # A sends the parity. B requests an index. A replies, then B responds.
    p = sum(a)%2
    i = (sum(b)+p)%len(a)
    return (p,i,a[i],a[i]*b[i])


def rectangles(length):
    checks = hits = 0
    for i in range(length):
        for side in product(range(2),repeat=length-1):
            tr = {}
            for x,y in product(range(2),repeat=2):
                counts = Counter()
                for z in product(range(2),repeat=length-1):
                    a = [s*v for s,v in zip(side,z)]
                    b = [(1-s)*v for s,v in zip(side,z)]
                    a.insert(i,x)
                    b.insert(i,y)
                    counts[protocol(a,b)] += 1
                tr[x,y] = counts
            for row in set().union(*tr.values()):
                assert (tr[0,0][row]*tr[1,1][row]==tr[1,0][row]*tr[0,1][row])
                if row[1]==i and row[-1]:
                    assert not tr[0,0][row] and not tr[0,1][row] and not tr[1,0][row]
                    hits += tr[1,1][row]
                checks += 1
    assert hits
    print('rectangles and planted observations',checks,hits)


def batches():
    rng = Random(20261213)
    n = 6
    delta = 3
    def step(x,pairs):
        y = [0]*n
        for i,j in pairs:
            y[j] += x[i]
        return y
    def layer():
        return [(rng.randrange(n),rng.randrange(n)) for _ in range(n*delta)]
    def forward(layers):
        X = [[[int(i==j) for j in range(n)] for i in range(n)]]
        for A in layers:
            X.append([step(x,A) for x in X[-1]])
        return X
    def squared(row):
        return sum(x*x for x in row)
    def centered_frob(A):
        counts = Counter(A)
        return sum((counts[i,j]-F(delta,n))**2 for i,j in product(range(n),repeat=2))
    for _ in range(20):
        left = [layer(),layer()]
        X = forward(left)
        Z = forward([layer(),layer()])
        heads = [i for i,j in layer()]
        tails = [i for i,j in layer()]
        V = [sum(x[j] for j in tails) for x in Z[-1]]
        W = [[x[i] for i in heads] for x in X[-1]]
        def groups(value):
            return [value,[a for a in range(n) if a not in value]]
        def degrees(G):
            return [sum(V[s]*W[s][e] for s in G) for e in range(len(heads))]
        # Choose the partition after seeing both halves, maximizing overlap.
        partition = max((groups([0,i,j]) for i in range(1,n)
                         for j in range(i+1,n)),
                        key=lambda row:sum(squared(degrees(g)) for g in row))
        U = squared(V)
        for i,A in enumerate(left):
            T = squared([v*sum(x) for v,x in zip(V,X[i])])
            U = 2*centered_frob(A)*U+F(2*delta**2*3,n)*T
            # Frobenius dominates spectral norm. Check this looser recurrence.
            actual = sum(squared([sum(V[s]*X[i+1][s][j] for s in g)
                                  for j in range(n)]) for g in partition)
            assert U>=actual
        for g in partition:
            raw = [sum(sum(W[s][e]*Z[-1][s][f] for s in g) for f in tails)
                   for e in range(len(heads))]
            assert raw==degrees(g)
        assert sum(squared(degrees(g)) for g in partition)<=max(Counter(heads).values())*U
    print('adaptive weighted partitions OK')


if __name__=='__main__':
    embed()
    rectangles(5)
    batches()
