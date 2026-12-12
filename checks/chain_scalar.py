"""Two-layer diagnostic. General decomposition and exact demand testing.
Guard the entire run by the deterministic exact-rate branch of M165.
"""
from fractions import Fraction
from random import Random
from chain_paths import Solver
from chain_delta import DeltaLayer
from chain_terminal import Terminal,base
from projected import Projection
from scalar_flat import ScalarFlat
from targets import inverse


class Layer(DeltaLayer):
    def __init__(self,g,edges,rng,stats,level):
        self.bits = Random(rng.getrandbits(128))
        super().__init__(g,edges,rng,stats,level)

    def refresh(self,edges):
        # Diagnostic parallel IDs only in the first top installation.
        self.split = 16 if self.key=='0_' and not self.stats['refinements'] else 1
        self.stats['refinements'] += self.split>1
        self.project = Projection(self.atoms(edges),self.rep)
        B = self.stats['bound']
        assert len(self.project.edges)<=B
        N = max(16,16*B)
        self.tab = ScalarFlat(self.project.out,4*B,B,N,Fraction(1,32),self.bits)
        # Every possible block uses degree <= 4B and b >= 1. No table in
        # this run needs rescaling. Reject a workload outside this regime.
        assert inverse(N,4*B,1,self.tab.delta)==1
        self.tab.limit = max(1,B//3)
        self.out = self.tab.table
        self.last = {}
        self.report()

    def report(self):
        t = self.tab
        s = t.base.stats+t.closed+t.stats+self.project.stats
        assert not s['random']
        for k in ('averages','checks','accepted','rejects','exact','nodes','refresh',
                  'static_delete','births','withdrawals','visits','exposed','sweeps'):
            self.stats[self.key+k] += s[k]-self.last.get(k,0)
        self.last = s
        self.active = False


class Scalar(Terminal):
    layer_type = Layer

    def init(self,stage,initial=None):
        self.stats['bound'] = self.m*(16 if not self.stats['refinements'] else 1)
        Solver.init(self,stage,initial)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    ans,stats = base.solve(2,[(0,1,3)],111,Scalar)
    assert ans==(3,[3],{0})
    assert all(stats[k] for k in ('move0','move1','move2','augmentations','routed',
                                  'redraw0','redraw1','overflow','weight','reverse',
                                  '0_accepted','0_exact','0_checks','1_refresh'))
    assert stats['probes']==stats['marks']+2*stats['reported']
    assert stats['pieces']==stats['blocks']+stats['boundary']
