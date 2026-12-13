"""Delta solver with an exact polynomial terminal test instead of enumeration."""
from chain_delta import Delta,base
from chain_snapshot import width
from terminal import demand_cut,verify


class Terminal(Delta):
    def terminal(self):
        last = self.layers[-1]
        g,E = last.mass,last.out
        result = demand_cut(g,E,base.J)
        verify(g,E,base.J,result)
        side,_,rounds = result
        self.stats['augmentations'] += rounds
        if side is None:
            self.stats['routed'] += 1
            return []
        return [(self.depth,None,side,width(E,side),sum(g[v] for v in side))]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    ans,stats = base.solve(2,[(0,1,3)],111,Terminal)
    assert ans==(3,[3],{0})
    assert all(stats[k] for k in ('move0','move1','move2','augmentations','routed',
                                  'redraw0','redraw1','overflow','weight','reverse'))
    assert stats['probes']==stats['marks']+2*stats['reported']
    assert stats['pieces']==stats['blocks']+stats['boundary']
