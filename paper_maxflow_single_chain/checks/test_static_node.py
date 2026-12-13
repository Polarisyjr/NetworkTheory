"""Replay M201-215 with exact probabilities and scripted exceptional paths."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product, chain
from scalar_partition import probe, sweep, node
from height_prune import Heights
from test_scalar import Signs


def width(edges, S):
    return sum((i in S) != (j in S) for i,j in edges)


def conditional():
    # One pair and an isolated vertex. Use the actual probes, but a
    # shortened cap and exponent to keep the exact probability visible.
    n, d, den = 3, 2, 512*5
    edges = [(0,1)]
    V = set(range(n))
    all_bits = list(product((0,1),repeat=n))
    alive = F(1)
    hazard = F(0)
    suppressed = F(0)
    records = []
    for t in range(1,4):
        # Any removal splits immediately. Otherwise exactly t averages
        # have been performed after this round, even on constant signs.
        passed = proceed = 0
        for bits in all_bits:
            z,Z = probe(n,d,[edges]*(t-1),V,Signs(bits))
            if 128*den**2*(z[0]-z[1])**2 < d*Z:
                s = sweep(z,Z,edges,d,den)
                assert 128*t*len(s) >= n and width(edges,s)==0
            else:
                proceed += 1
            z,Z = probe(n,d,[edges]*t,V,Signs(bits))
            passed += 32*Z <= (n*(2*d)**t)**2
        assert proceed == 6 and passed == 2
        remain = F(proceed,len(all_bits))
        # All outputs in this unsplit state have zero expansion.
        q = F(passed,len(all_bits))**(12*t) if t<3 else F(1)
        hazard += alive*remain*q
        suppressed += alive*(1-remain)
        alive *= remain*(1-q)
        records.append((remain,q))
    assert hazard+suppressed==1 and alive==0
    risk = F(0)
    for remain,q in reversed(records):
        risk = remain*(q+(1-q)*risk)
    assert risk==hazard and risk > F(3,4)**3
    assert risk == F(3,4)*(F(1,4)**12+(1-F(1,4)**12)*F(3,4)*
                          (F(1,4)**24+(1-F(1,4)**24)*F(3,4)))
    print('three decisions, exact exceptional probability',risk)


def paths():
    # A legal high degree bound supplied entirely by implicit padding.
    # First move removes vertex 0. Step 2 is constant on the active set.
    # Check both split priority and a very unlikely false acceptance.
    d = 1 << 44
    h = (2*d-1).bit_length()
    for n in (256,257):
        cut = [1]+[0]*(n-1)
        reject = [0,1]+[0]*(n-2)
        constant = [0]*n
        extras = 0 if n==256 else 12*(10*h+2)
        stats = Counter()
        tape = Signs(chain(cut,reject,constant, [0]*(n*extras)))
        core,b = node(n,d,[(0,1),(1,2)],h,8,tape,stats)
        assert next(tape.bits,None) is None
        assert core == set(range(1,n))
        assert stats['sweeps']==stats['averages']==stats['rejects']==1
        assert stats['checks']==1+extras
        assert stats['splits']==int(n==256)
        if n==256:
            assert b is None
        else:
            assert b==43 and stats['accepted']==stats['trim_calls']==1
            assert width([(1,2)],{3})==0  # genuine bad output on this tape
        print('scripted node',n,'checks',stats['checks'],'split',stats['splits'],'b',b)


class Audit(Heights):
    def trim(self, j):
        old = set(self.live)
        S = {i for i in old if self.h[i] >= (j-1)*self.k+1}
        current = [self.a[e] for e in self.arcs]
        entering = width(current,S)
        lost = sum(self.outside[i] for i in S)+width(self.a,S)-entering
        boundary = lambda X: sum(self.outside[i] for i in X)+width(self.a,X)
        left = boundary(old)
        result = super().trim(j)
        assert self.live == old-S
        right = boundary(self.live)
        assert right+lost == left+entering
        assert 13*sum(self.d[i] for i in S)+16*self.b*entering <= 16*self.b*lost
        assert 16*self.b*right+13*sum(self.d[i] for i in S)<=16*self.b*left
        return result


def ports():
    edges = list(combinations(range(6),2))+[(5,6),(5,7)]
    ext = [0]*6+[2,3]
    a = Audit([16]*8,edges,32,ext)
    a.audit()
    assert a.live == set(range(6))
    for k in range(1,4):
        for X in combinations(a.live,k):
            internal = width([edges[e] for e in a.arcs],X)
            lost = sum(ext[i] for i in X)+width(edges,X)-internal
            assert 4*16*k <= 32*(internal+lost)
            assert 3*16*k <= 16*4*internal
    print('trims',a.stats['trims'],'removed',8-len(a.live),'core cuts',41)


if __name__ == '__main__':
    conditional()
    paths()
    ports()
