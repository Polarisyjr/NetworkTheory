"""Bounded zero-start prefix coupling M160 to the M154–155 clock."""
from fractions import Fraction
from random import Random
from unittest.mock import patch
from chain_boundary import SparseChain, base
from boundary import Boundary


def prefix(length):
    rng = Random(109)
    arcs = [(0,1,4),(1,2,2),(0,2,1)]
    _,d,c = base.prepare(3,arcs,0,2,rng)
    t = SparseChain(d,c,rng)
    # Only this diagnostic chooses ranked cones. Include the choice in
    # the family cache key even if older trials were run in this process.
    with patch.object(base,'USE_RANKED',True):
        count = 0
        for k in range(-4*t.l,8*t.l+1):
            if sum(t.y[i]*v for i,v in enumerate(d))<0:
                t.y = dict.fromkeys(t.V,0)
            t.init(k)
            steps = 0
            while count < length:
                options = t.query()
                if not options:
                    if t.failure():
                        break
                    continue
                assert isinstance(t.clk.b,Boundary)
                t.move(max(options,key=lambda z: Fraction(abs(z[4]),z[3])))
                count += 1
                steps += 1
                if steps%t.m==0:
                    t.init(k)
            if count==length:
                break
    s = t.stats
    assert all(s[key] for key in ("move0","move1","move2","double","all_cuts","weight","overflow","nonzero"))
    assert count==length and s['probes']==s['marks']+2*s['reported']
    assert s['pieces']==s['blocks']+s['boundary']
    assert sum(s['move'+str(i)] for i in range(3)) == length
    print('prefix',count,'stage',k,[(key,s[key]) for key in (
        'move0','move1','move2','double','all_cuts','reported','weight',
        'redraw0','redraw1','overflow','nonzero','boundary','probes')])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    with patch.object(base,'USE_RANKED',True):
        base.feedback()
    prefix(1024)
