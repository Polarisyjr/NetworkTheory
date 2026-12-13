"""Compare generated labels, input-only probes and an independent exact verifier."""
from collections import Counter
from itertools import product
from math import log2
from random import Random
from curve_bridge import draw,lift
from curve_grid import cube
from curve_signal import prepare,choices,recover,truth,diagonal


def direct(g,marks,r,source,i):
    k = len(g)
    q = k*r//sum(row[0]==2 for row in g)
    best = None
    for word in product((0,1),repeat=r):
        bits = iter(word)
        x = source
        score = 0
        for off in range(q):
            d,_,dest = g[(i+off)%k]
            x = dest[d*x+(next(bits) if d==2 else 0)]
            score += marks[(i+off+1)%k][x]
        if best is None or score>best[0]:
            best = score,word[0]
    return best[1]


def run(l,b,L,r):
    rng = Random(90+l)
    if l:
        nv,E = cube(l,l+123)
        n = 2*len(E)
        pairs,walks = draw(nv,E,96*n,12,rng)
    else:
        n = 4096
        pairs = [(rng.randrange(n),rng.randrange(n)) for _ in range(n*(n+1).bit_length()**2)]
    g = prepare(n,pairs,b,L)
    sol = set(truth(g))
    assert sol
    active = [{pairs[path[i]][0] for path in sol} for i in range(b*L)]
    series = []
    def check(marks):
        paths,cycles = recover(g,pairs,marks,r)
        assert set(paths)<=sol
        used = {e for path in paths for e in path}
        assert len(used)==len(paths)*b*L
        assert Counter(e for C in cycles for e,s in C)==Counter(used)
        for C in cycles:
            assert len(C)==len({pairs[e][0] for e,_ in C})
            assert all(s==1 and pairs[C[i-1][0]][1]==pairs[e][0] for i,(e,s) in enumerate(C))
        if l:
            lift(E,walks,cycles)
        series.append(len(paths))
    for alpha in (1,.85,.65,.5):
        labels = [[int(rng.random()<(alpha if j in row else 1-alpha))
                   for j in range(n)] for row in active]
        check(labels)
    if l:
        policy = choices(g,labels,r)
        assert all(direct(g,labels,r,x,i)==v for i,row in policy.items() for x,v in enumerate(row))
    for reps in (1,8):
        check(diagonal(g,reps,Random(411+reps)))
    check(diagonal(g,8,Random(419),shared=True))
    print('grid' if l else 'iid',n,b,L,len(sol),series)


def small():
    # Exact second moments of every signed one-lap estimate.
    n = 4
    rng = Random(18)
    pairs = [(x,rng.randrange(n)) for x in range(n) for _ in range(9)]
    assert prepare(n,pairs,4,2) is None
    graph = prepare(n,pairs,3,2)
    paths = list(truth(graph))
    assert paths
    for i in range(len(graph)):
        for x in range(n):
            counts = Counter()
            for word in product((0,1),repeat=3):
                bits = iter(word)
                y = x
                for d,_,dest in graph[i:]+graph[:i]:
                    y = dest[d*y+(next(bits) if d==2 else 0)]
                counts[y] += 1
            assert counts[x]==sum(pairs[path[i]][0]==x for path in paths)
            samples = [z[x]*sum(v*z[j] for j,v in counts.items())
                       for z in product((-1,1),repeat=n)]
            assert sum(samples)==len(samples)*counts[x]
            assert sum((v-counts[x])**2 for v in samples)==len(samples)*sum(
                v**2 for j,v in counts.items() if j!=x)
    print('signed probes exact first and second moments',len(graph)*n)


def channel():
    # Exact probabilities of both threshold errors lie below relative entropy bounds.
    from math import comb
    def D(u,v):
        return u*log2(u/v)+(1-u)*log2((1-u)/(1-v))
    for u in (.55,.75,.875):
        for v in (.1,.25,.5,.9,.95):
            for q in (3,8,35,110):
                p = sum(comb(q,j)*v**j*(1-v)**(q-j) for j in range(q+1)
                        if (j/q>=u if v<u else j/q<=u))
                assert p<=2**(-q*D(u,v))*(1+1e-10)
    print('channel tail checks',60)


if __name__=='__main__':
    for l,b,L,r in [(3,3,3,2),(4,4,4,2),(5,5,4,2),(0,7,7,2)]:
        run(l,b,L,r)
    small()
    channel()
