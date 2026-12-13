"""Exact tests of the static event, independent of the pruning algorithm."""
from fractions import Fraction
from itertools import combinations, product
from targets import inverse


def exhaustive():
    # Deliberately below the prescribed rate so that both outcomes occur.
    n = 5
    edges = [(i,(i+1)%n) for i in range(n)] + [(0,1),(0,2),(3,4)]
    full = (1<<n)-1
    bits = [[i for i in range(n) if x>>i&1] for x in range(full+1)]
    checked = good = states = arms = 0
    threshold = 4
    for y in product((-1,1),repeat=len(edges)):
        checked += 1
        err = [[0]*n for _ in range(n)]
        for (u,v),t in zip(edges,y):
            err[u][v] += t
            err[v][u] += t
        degree = list(map(sum,err))
        # DP over the set already gone and the number of nonzero signs.
        # Each next sign takes either zero or the sign of the row.
        best = [[0]]
        ok = True
        for X in range(1,full+1):
            r = len(bits[X])
            row = [0]*(r+1)
            issued = sum(t for (u,v),t in zip(edges,y) if X>>u&1 or X>>v&1)
            inside = sum(t for (u,v),t in zip(edges,y) if X>>u&1 and X>>v&1)
            assert sum(degree[i] for i in bits[X])-issued == inside
            for i in bits[X]:
                prev = X^(1<<i)
                z = sum(err[i][j] for j in bits[full^prev])
                assert z == sum(t for (u,v),t in zip(edges,y)
                                if i in (u,v) and not (prev>>u&1 or prev>>v&1))
                for c,a in enumerate(best[prev]):
                    arms += 1
                    row[c] = max(row[c],a)
                    row[c+1] = max(row[c+1],a+abs(z))
            best.append(row)
            assert abs(issued) <= row[r]
            ok &= all(2*a<=threshold*c for c,a in enumerate(row) if r<=16*c)
        if not ok:
            continue
        good += 1
        for S in range(1,full+1):
            z = {i:sum(err[i][j] for j in bits[S]) for i in bits[S]}
            if max(map(abs,z.values()))>threshold:
                continue
            X = S
            while X:
                states += 1
                inside = sum(err[i][j] for i,j in combinations(bits[X],2))
                cross = sum(err[i][j] for i in bits[X] for j in bits[S^X])
                assert sum(z[i] for i in bits[X])-2*inside == cross
                assert abs(inside) <= threshold*len(bits[X])
                assert abs(cross) <= 3*threshold*len(bits[X])
                X = (X-1)&S
    assert 0<good<checked
    print('samples, accepted, DP transitions, live set/side checks',checked,good,arms,states)


def star():
    # K_(2L+1) doubled plus one extra edge per spoke. One coin hit per
    # doubled pair. The extra spokes split evenly into hits and misses.
    D = 1<<43
    L = D//8
    n = 2*L+1
    N = n*(n-1)+2*L
    delta = Fraction(1,128)
    phi = Fraction(1,8)
    b = 32
    assert 6*L<=D and n>=2*phi*D and delta<=3*phi/16
    assert inverse(N,D,b,delta)==2
    # All leaves have absolute error <=1. At the center the row costs
    # at most R-1 in a word of length R, since the initial sum is zero.
    assert 1+16*b<=delta*D/2
    # After L misses depart the center is over threshold.
    assert L>delta*D and 16*b<L+1
    print('symbolic star vertices, inverse rate, center error, threshold',
          n,2,L,int(delta*D))


def rates():
    count = 0
    for N in (16,1023,1024,1<<70,1<<128):
        for b in (1,32,137):
            for d in (1,8,127,1<<22):
                for D in (1,N//2,N-1,N):
                    a = inverse(N,D,b,Fraction(1,d))
                    need = 65536*(2*N-1).bit_length()*b*d*d
                    assert a>0 and a&(a-1)==0 and D<2*a*need
                    assert a==1 or D>=a*need
                    count += 1
    print('exact dyadic rates',count)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rates()
    exhaustive()
    star()
