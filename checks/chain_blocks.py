"""Connect the M117 detector to the M104 two-level diagnostic solver."""
from random import Random
import test_integrated as base
from blocks import Blocks
from tour import Connectivity


def basis(levels):
    edges = {}
    for j,L in enumerate(levels):
        for i in L.sides:
            edges[j,i] = (L.V[i],L.V[L.f.par[i]])
    roots = sorted(levels[-1].roots)
    for x in roots[1:]:
        edges[base.DEPTH,x] = roots[0],x
    return edges


class BlockClock:
    detector = Blocks

    def __init__(self,m,T,stats):
        self.m,self.T,self.stats = m,T,stats
        self.alerts = set()
        self.b = None
        self.offset = None
        self.tol = T*T//(256*base.J)

    def install(self,levels,reset):
        tree = basis(levels)
        edges = levels[0].edges
        n = len(levels[0].V)
        self.set_basis(n,tree,edges)

    def set_basis(self,n,tree,edges):
        if self.b is None:
            self.b = self.detector(n,tree,edges,sorted({w for a,b,w in edges.values()}),
                            self.m,self.tol,None)
            self.b.stats = self.stats
            return
        b = self.b
        drop = [e for e,row in b.tree.items() if tree.get(e)!=row]
        add = {e:row for e,row in tree.items() if b.tree.get(e)!=row}
        b.exchange(drop,add)
        self.stats['links'] += len(add)
        for e,row in edges.items():
            if b.edges[e]!=row:
                w = row[2]
                if w not in b.graph:
                    g = b.graph[w] = Connectivity(n)
                    for k,(u,v) in b.tree.items():
                        g.insert(('basis',k),u,v)
                b.edit(e,row)
        assert b.tree==tree and b.edges==edges

    def move(self,j,i,S,delta):
        b = self.b
        if j<base.DEPTH:
            e = j,i
            u,v = b.tree[e]
            assert (u in S)!=(v in S)
            found = b.move([e],[(u if u in S else v,delta)])
        else:
            found = b.move([e for e in b.tree if e[0]==base.DEPTH],[(x,delta) for x in S])
        self.alerts.update(found)

    def compare(self,y):
        assert all(y[u]-self.offset[u]==v.value() for u,v in enumerate(self.b.current.node))

    def audit(self):
        assert not self.alerts


class BlockChain(base.Chain):
    clock_type = BlockClock

    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        # Independent stream persists across full reads and stages.
        self.shifts = Random(117)

    def init(self,stage,initial=None):
        super().init(stage,initial)
        self.clk.offset = self.y.copy()
        self.clk.b.rng = self.shifts

    def assert_state(self):
        super().assert_state()
        if self.clk.offset is not None:
            self.clk.compare(self.y)
            assert self.clk.b.tree==basis(self.layers)
            assert self.clk.b.edges==self.edges


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    base.USE_CONES = True
    result,counts = base.solve(2,[(0,1,3)],111,BlockChain)
    assert result==(3,[3],{0})
    assert all(counts[k] for k in ('move0','move1','move2','redraw0','redraw1',
                                   'weight','links','overflow','blocks','reported'))
