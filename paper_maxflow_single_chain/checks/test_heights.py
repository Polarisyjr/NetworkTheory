"""M174-177. Independent audits of vertex-height pruning, also during settlement."""
from itertools import combinations, product
from random import Random
from unittest.mock import patch
import frozen
import test_cohorts
import test_frozen
import test_flat
from height_prune import Heights, clip, cost
from test_unit_prune import ratio


class Checked(Heights):
    def tick(self,u,step):
        prev = self.energy()
        mass = sum(self.q[v] for v in self.live)
        super().tick(u,step)
        assert self.energy()+self.d[u]<=prev
        assert sum(self.q[v] for v in self.live)==mass
        self.stats['checked_ticks'] += 1

    def trim(self,i):
        mass = sum(self.q[v] for v in self.live)
        val = self.energy()
        S,inner,cut = super().trim(i)
        size = sum(self.d[u] for u in S)
        assert self.energy()<=val+32*self.b*self.H*len(cut)
        assert sum(self.q[v] for v in self.live)+13*size+16*(self.c-self.b)*len(cut)<=mass
        return S,inner,cut


def static():
    E = list(combinations(range(6),2))+[(5,6)]
    p = Checked([8]*7,E,32,[0]*6+[2])
    assert p.initial==[({6},set(),{15})] and len(p.live)==6
    assert sum(p.q[v] for v in p.live)==16*32
    p.audit()
    # The bottom band need not saturate its crossing. Give the small
    # row priority to make the exact deficit independent of set order.
    class Priority(Checked):
        def settle(self):
            self.high.pop(1)
            self.mark(1)
            return super().settle()
    partial = Priority([96,3,2],[(1,2)],2,[96,2,0])
    partial.audit()
    assert partial.initial==[({0,1},set(),{0})]
    assert partial.h==[33,16,0] and partial.stats['loss']==16 and partial.q[2]==32
    # Force the full theoretical height, without the early band shortcut.
    r = Checked([1,1],[],2,[1,0],early=False)
    assert r.stats['peak']==r.H and r.initial==[({0},set(),set())]
    r.audit()
    print('outside port trim, crossing count, ticks, forced full height',
          p.stats['volume'],p.stats['boundary'],p.stats['checked_ticks'],r.H)


def exhaustive():
    smooth = histories = tests = ticks = 0
    for k in (1,16,64):
        for x in range(-k-4,k+5):
            for t in range(-5,6):
                assert cost(x+t,k)-cost(x,k)<=2*t*clip(x,k)+t*t
                smooth += 1
    # Include zero multiplicity, padding, and parallel IDs.
    for mult in product(range(3),repeat=3):
        E = [e for e,k in zip(combinations(range(3),2),mult) for _ in range(k)]
        if not E:
            continue
        deg = [1+sum(i in e for e in E) for i in range(3)]
        phi = ratio(range(3),E,deg)
        if not phi:
            continue
        b = -(-4//phi)
        for c in (b,2*b):
            for start in range(len(E)):
                p = Checked(deg,E,b,c=c)
                histories += 1
                while p.arcs:
                    old = p.arcs.copy()
                    e = start if start in old else min(old)
                    gone = p.erase(e)
                    assert old == p.arcs | {e} | set().union(*(cut|inner for _,inner,cut in gone))
                    assert len(old)==len(p.arcs)+1+sum(len(cut)+len(inner) for _,inner,cut in gone)
                    p.audit()
                    assert (b+c)*ratio(p.live,[E[i] for i in p.arcs],deg)>=3
                    if b==c:
                        assert 8*ratio(p.live,[E[i] for i in p.arcs],deg)>=3*phi
                    tests += 1
                ticks += p.stats['checked_ticks']
    print('smooth, small histories, stable checks, audited ticks',smooth,histories,tests,ticks)


def signed():
    rng = Random(16)
    E = list(combinations(range(16),2))*2
    p = Checked([30]*16,E,8,c=16)
    while p.arcs and not p.stats['trims']:
        e = max(sorted(p.arcs),key=lambda i:(0 in E[i],rng.random()))
        p.erase(e)
        p.audit()
    assert p.stats['down'] and p.stats['negative'] and p.stats['boundary']
    assert p.stats['boundary']<=2*p.deleted
    print('signed targeted deletes, stats',p.deleted,sorted(p.stats.items()))


def dense():
    # Two vertices, arbitrary parallel degree. Exercise the two-way
    # pruner without a bound on the maximum degree.
    E = [(0,1)]*4096
    p = Heights([4096]*2,E,4,c=12)
    for i in range(1025):
        p.erase(i)
    p.audit()
    assert p.stats['volume'] == 8192 and not p.live
    print('parallel degree, erasures, weighted scans',4096,p.deleted,p.stats['up']+p.stats['down'])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    static()
    exhaustive()
    signed()
    dense()
    test_cohorts.run(heights=True)
    with patch.object(frozen.FrozenBlock,'pruner',Heights):
        test_frozen.attack()
        test_frozen.matched()
        test_flat.run(incremental=True)
