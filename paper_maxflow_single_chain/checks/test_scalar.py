"""M180-182. Small exact sign laws, adaptive recursion and a complete Flat table."""
from collections import Counter
from fractions import Fraction
from itertools import product, combinations
from random import Random
from scalar_partition import partition, probe, trim
from scalar_flat import ScalarFlat
from test_flat import patch


class Signs:
    def __init__(self,bits):
        self.bits = iter(bits)

    def getrandbits(self,n):
        assert n==1
        return next(self.bits)


def laws():
    n,d = 6,8
    full = list(combinations(range(n),2))+[(1,2)]
    live = set(range(n))
    steps = []
    A = [[int(i==j) for j in range(n)] for i in range(n)]
    histories = bad = quiet = 0
    for t in range(12):
        if t in (2,5):
            live.remove(max(live))
        r = len(live)
        C = {i:[r*v-sum(A[j][k] for j in live) for k,v in enumerate(A[i])]
             for i in live}
        phi = sum(v*v for row in C.values() for v in row)
        den = r*(2*d)**t
        total = fourth = passed = 0
        for bits in product(range(2),repeat=n):
            z,Z = probe(n,d,steps,live,Signs(bits))
            assert z=={i:sum(v*(2*b-1) for v,b in zip(row,bits)) for i,row in C.items()}
            total += Z
            fourth += Z*Z
            passed += 32*Z<=den*den
            histories += 1
        assert total==phi*(1<<n) and fourth<=3*phi*phi*(1<<n)
        if 16*phi>den*den:
            bad += 1
            assert passed*12<=11*(1<<n)
        quiet += passed
        edges = [(u,v) for u,v in full if u in live and v in live]
        steps.append(edges)
        M = [[int(i==j)*2*d for j in range(n)] for i in range(n)]
        for u,v in edges:
            M[u][u] -= 1
            M[v][v] -= 1
            M[u][v] += 1
            M[v][u] += 1
        A = [[sum(x*y for x,y in zip(row,col)) for col in zip(*A)] for row in M]
    assert 0<bad<t+1
    print('sign projections, large-potential histories, quiet probes',histories,bad,quiet)


def recursion():
    stats = Counter()
    for k in (1,2,3):
        n = 8*k
        E = [(u,v) for u,v in combinations(range(n),2) if u//8==v//8]
        blocks = partition(range(n),dict(enumerate(E)),8,128,Random(174+k),stats)
        assert len(blocks)==k
        assert {tuple(sorted(s)) for s,b in blocks}=={tuple(range(i,i+8)) for i in range(0,n,8)}
        for s,b in blocks:
            assert 4*8<=b*4
    assert stats['sweeps'] and stats['rejects'] and stats['splits']
    # Separate port test, since a removal already splits every tiny node.
    E = list(combinations(range(6),2))+[(5,6),(6,1023),(6,1023)]
    core = trim(1024,8,E,set(range(1023)),4,stats)
    assert core==set(range(1023))-{6}
    print('scalar decisions and outside-port trim',sorted(stats.items()))


def table():
    E = {i:(u,v,1) for i,(u,v) in enumerate(combinations(range(16),2))}
    T = ScalarFlat(E,480,121,1920,Fraction(1,16),Random(182))
    assert T.factor==Fraction(16,15) and T.base.stats['exact']
    patch(T,[0],{0:E[0]})
    patch(T,list(E),E)
    assert T.generation==1 and T.base.stats['exact'] and not T.base.stats['random']
    assert Counter(T.table.values())==Counter(E.values())
    print('retained IDs, generation, accepted nodes, exact blocks',
          len(T.table),T.generation,T.base.stats['accepted'],T.base.stats['exact'])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    laws()
    recursion()
    table()
