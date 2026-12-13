"""Exact frame checks for two finite samples and endpoint-only packs."""
from collections import Counter
from fractions import Fraction as F
from random import Random
from curve_bridge import draw,pack,lift
from curve_grid import cube
from test_curve_bridge import cycles
from test_curve_catalog import blank,positive,outer


def test(L,seed,rounds,T):
    n,edges = cube(L,seed,True)
    m = len(edges)
    rng = Random(seed)
    hits = count = peak = empty = 0
    M = blank(m)
    bound = [0]*m
    for _ in range(rounds):
        pairs,paths = draw(n,edges,6*m,T,rng)
        load = Counter(i for row in paths for i,b in row)
        peak = max(peak,max(load.values()))
        packing = pack(2*m,pairs,12)
        cols = lift(edges,paths,packing)
        hits += sum(map(len,packing))
        count += len(cols)
        for c in cols:
            empty += not c
            outer(M,c,c,1)
            size = sum(map(abs,c.values()))
            for i,v in c.items():
                bound[i] += abs(v)*size
    assert max(bound)<=peak*T*12*rounds
    basis = cycles(n,edges)
    # Certify M >= rounds * I on the circulation subspace.
    rows = [[sum((M[i][j]-rounds*(i==j))*v for i,v in a.items())
             for j in range(m)] for a in basis]
    positive([[sum(row[i]*w for i,w in b.items()) for b in basis] for row in rows])
    print('side edges walks packed cycles empty peak_load',L,m,rounds*6*m,
          hits,count,empty,peak)


if __name__=='__main__':
    test(3,126,5,21)
    test(4,127,5,40)
