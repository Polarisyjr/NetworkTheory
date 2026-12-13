"""Two exact tables, including nontrivial sampling by dyadic parallel groups.
Exercise decomposition, pruning, retirement, reinstallation and demand tests.
"""
from collections import Counter
from fractions import Fraction
from random import Random
from chain_delta import Balanced
from scalar_flat import ScalarFlat, ScalarStatic
from terminal import demand_cut,verify
from test_flat import patch


class Paired(Balanced):
    def rate(self,pairs,d,ctx):
        # On these tiny tables the general rate is one. Use a cheaper exact
        # encoding, if every copy pair has a common dyadic divisor.
        groups = Counter(tuple(sorted(pair)) for pair in pairs.values())
        div = min(4,min(z&-z for z in groups.values()))
        self.freq = Counter()
        ctx.stats['paired'] += div>1
        assert ctx.delta*d<1
        return div

    def choose(self,i):
        pair = tuple(sorted(self.prune.a[i]))
        self.freq[pair] += 1
        keep = self.freq[pair]%self.inv==0
        if keep and self.inv>1:
            self.ctx.stats['live_samples'] += 1
        return keep


class Build(ScalarStatic):
    block_type = Paired


class Table(ScalarFlat):
    def static_type(self,edges,cap,target,delta,rng):
        return Build(edges,cap,self.N,delta,rng)


def same(raw,t):
    sums = []
    for table in (raw,t.table):
        pairs = Counter()
        for u,v,w in table.values():
            pairs[min(u,v),max(u,v)] += w
        sums.append(pairs)
    assert sums[0]==sums[1]


def run():
    # On each of two pairs the first table emits 16 exact bundles of
    # the same weight. The second table sees the projected IDs.
    E = {i:(i//64,i//64+1,1) for i in range(128)}
    rng = Random(186)
    a = Table(E,512,128,2048,Fraction(1,32),rng)
    same(E,a)
    assert a.base.stats['paired'] and len(a.table)==32
    def out(edits):
        return {k:(u%2,v%2,w) for k,(u,v,w) in edits.items()}
    b = Table(out(a.table),512,128,2048,Fraction(1,32),rng)
    assert len(b.table)==8
    evidence = Counter()
    for step in range(6):
        if step:
            if step==4:
                ids = sorted(E)
            else:
                ids = [0 if step in (1,5) else 64]
            for i in ids:
                x,y,w = E[i]
                E[i] = y,x,(2 if step!=4 and w==1 else 1)
            gone,new = patch(a,ids,{i:E[i] for i in ids})
            patch(b,sorted(gone),out(new))
        same(E,a)
        assert out(a.table)==b.edges
        same(out(E),b)
        cap = sum(row[2] for row in E.values())
        for z in (cap,cap+1):
            g = {0:z,1:-z}
            ans = demand_cut(g,b.table,1,audit=True)
            verify(g,b.table,1,ans)
            assert (ans[0] is None)==(z<=cap)
            evidence['routed' if ans[0] is None else 'violated'] += 1
    for name,t in (('upper',a),('lower',b)):
        s = t.audit()+t.stats
        assert all(s[k] for k in ('accepted','paired','degree_scans','released'))
        print(name,[(k,s[k]) for k in ('accepted','paired','degree_scans','budget','released','refresh')])
    print('terminal',sorted(evidence.items()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    run()
