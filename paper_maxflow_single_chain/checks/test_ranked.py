"""M160. Adaptive cone thresholds and integer MWU with the reduced row price."""
from fractions import Fraction
from itertools import product
from test_cones import main
from cones import ranked_parameters, cones, loads


def compare():
    # No large graph allocation. Use an explicit parameter comparison below.
    for pbits in (8, 16, 32, 64, 128):
        p = 2**pbits-1
        b = (4*p).bit_length()
        D = 4*(2*p*(p+1)).bit_length()
        old = 8*(6+32*b*D)*D
        new = 48*D + 256*D*b.bit_length()*(D+b-1)
        assert new < old
        print('p bits, old P, new P',pbits,old,new)


def harmonic():
    for b in range(1, 257):
        total = sum(Fraction(1,1<<(j.bit_length()-1)) for j in range(1,b+1))
        assert total <= b.bit_length()


def jumps():
    # Equal-distance spokes. The cone starting at vertex 1 must absorb
    # the outer path. Many parallel spokes at one vertex cause a jump.
    for n, extra in ((129,0),(65,1024)):
        edges = [(0,i,1) for i in range(1,n)] + [(0,3,1)]*extra
        edges += [(i,i+1,2**40) for i in range(1,n-1)]
        tree,stats = cones(n,edges,[1]*len(edges),audit=True,ranked=True)
        assert stats['top_grow'] == n-2
        # Spokes other than the one to the first vertex must stay outside.
        assert [edges[e] for e in tree if edges[e][0]==0] == [(0,1,1)]
        actual = loads(n,edges,tree)
        assert actual[0] == n-1+extra
        assert all(actual[n-2+extra+i] == 2**40+n-1-i+extra*(i<3)
                   for i in range(1,n-1))
        ranks = [(2+3*(i-1)+extra*(i>=3)-(i==n-1)).bit_length()
                 for i in range(1,n)]
        jump = max(t-s for s,t in zip(ranks,ranks[1:]))
        if extra:
            assert jump > 5
        print('spokes, parallel extras, forced grows, largest rank jump',
              n-1,extra,n-2,jump)


def small():
    # All 2^6 capacity assignments, with three distinct weight profiles.
    ids = [(0,1),(1,2),(2,3),(3,0),(0,2),(0,1)]
    count = overlap = 0
    for c in product((1, 1<<20), repeat=6):
        G = [(u,v,z) for (u,v),z in zip(ids,c)]
        for w in ([1]*6,[1,3,7,13,20,50],[10000,1,1,100,1,1]):
            tree,s = cones(4,G,w,audit=True,ranked=True)
            cap = loads(4,G,tree)
            W = sum(w)
            value = sum(Fraction((6*w[e]+W)*u,c[e]) for e,u in cap.items())
            assert value * max(c) <= s['routed'] <= s['separated'] <= ranked_parameters(4,G)[2]*6*W*max(c)
            overlap += s['overlap'] > 0
            count += 1
    assert overlap > 0
    print('direct weighted row checks, strict route slack',count,overlap)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    harmonic()
    small()
    jumps()
    compare()
    main(ranked=True)
