"""M174+ diagnostic: deltas through heights, Flat, selector and basis.
Small graph only. Initial parallel refinement and balanced samples exercise
the two decremental tables. Audits below are deliberately exhaustive.
"""
from collections import Counter
from fractions import Fraction
from random import Random
import sys

from chain_paths import Solver, Layer, BasisClock, base
from height_prune import Heights
from flat import Flat, Static, ObservedBlock
from projected import Projection
from tour import Connectivity


class Balanced(ObservedBlock):
    pruner = Heights

    def rate(self,pairs,d,ctx):
        # Deterministic diagnostic. Lower the inverse until every
        # initial parallel bundle is sampled in exact proportion.
        inv = max(1,d//ctx.target)
        counts = Counter(pairs.values())
        while any(v%inv for v in counts.values()):
            inv //= 2
        ctx.stats['compressed'] += inv>1
        self.freq = Counter()
        return inv

    def choose(self,i):
        pair = self.prune.a[i]
        self.freq[pair] += 1
        keep = self.freq[pair]%self.inv==0
        if keep and self.inv>1:
            self.ctx.stats['live_samples'] += 1
        return keep

    def retire(self,gone,displaced):
        before = len(self.selected)
        super().retire(gone,displaced)
        if self.inv>1:
            self.ctx.stats['live_samples'] -= before-len(self.selected)

    def delete(self,e):
        p = self.prune.stats
        before = p['up']
        moved = super().delete(e)
        self.ctx.stats['degree_scans'] += p['up']-before
        return moved


class StaticHeight(Static):
    block_type = Balanced


class OneBuffer(Flat):
    static_type = StaticHeight


class DeltaLayer(Layer):
    def atoms(self,edges):
        if self.split==1:
            return edges
        ids = {}
        for e,(a,b,w) in edges.items():
            assert w%self.split==0
            for i in range(self.split):
                ids[e,i] = a,b,w//self.split
        return ids

    def refresh(self,edges):
        # Called only from Layer.__init__. The extra copies are confined
        # to the initial diagnostic installations of the top layer.
        self.split = 32 if self.key=='0_' and self.stats['refinements']<20 else 1
        self.stats['refinements'] += self.split>1
        self.project = Projection(self.atoms(edges),self.rep)
        B = max(1,len(self.project.edges),self.stats['bound'])
        self.tab = OneBuffer(self.project.out,4*B,B,8 if self.key=='0_' else 2,
                             Fraction(1,8*B),None)
        self.tab.limit = max(1,B//3)
        self.out = self.tab.table
        self.last = Counter()
        self.report()

    def report(self):
        tab = self.tab
        # Count changes using cumulative counters, not an output difference.
        s = tab.base.stats+tab.closed+tab.stats+self.project.stats
        for k in ('compressed','degree_scans','visits','exposed','refresh','released',
                  'static_delete','cancel','births','withdrawals','budget'):
            self.stats[self.key+k] += s[k]-self.last[k]
        self.last = s
        self.active = tab.base.stats["live_samples"]>0

    def publish(self,g,requests,gone,new):
        reply = self.activate(g,requests)
        if self.split>1:
            gone = [(e,i) for e in gone for i in range(self.split)]
        remove,insert = self.project.apply(gone,self.atoms(new),self.changed,self.rep)
        delta = self.tab.apply(sorted(remove),insert)
        self.report()
        return reply,delta


class DeltaClock(BasisClock):
    def install(self,levels,reset):
        d = len(levels)
        initial = self.b is None
        if initial:
            self.by_level = [{} for _ in range(d+1)]
            self.pending = {}
        old,new = {},{}
        for j in range(reset):
            L = levels[j]
            for e in L.retired:
                key = j,e
                old[key] = self.by_level[j].pop(key)
            L.retired.clear()
        for j in range(reset,d):
            L = levels[j]
            old.update(self.by_level[j])
            L.retired = []
            self.by_level[j] = {(j,e):(L.V[e],L.V[L.f.par[e]])
                                for e in L.f.cap if e not in L.f.cut}
            new.update(self.by_level[j])
        old.update(self.by_level[d])
        roots = sorted(levels[-1].mass)
        self.by_level[d] = {(d,x):(roots[0],x) for x in roots[1:]}
        new.update(self.by_level[d])
        n = len(levels[0].V)
        if initial:
            self.set_basis(n,new,levels[0].edges)
            return
        drop = [k for k,row in old.items() if new.get(k)!=row]
        add = {k:row for k,row in new.items() if old.get(k)!=row}
        self.b.exchange(drop,add)
        self.stats['links'] += len(add)
        for e,row in self.pending.items():
            w = row[2]
            if w not in self.b.graph:
                graph = self.b.graph[w] = Connectivity(n)
                for k,(u,v) in self.b.tree.items():
                    graph.insert(('basis',k),u,v)
                self.stats['new_scale'] += 1
            self.b.edit(e,row)
        self.pending.clear()


def pairs(edges):
    result = Counter()
    for u,v,w in edges.values():
        if u!=v:
            result[min(u,v),max(u,v)] += w
    return result


class Delta(Solver):
    layer_type = DeltaLayer
    clock_type = DeltaClock

    def init(self,stage,initial=None):
        # The diagnostic upper bounds allow an exact representation
        # even when none of the tiny blocks can be compressed.
        self.stats['bound'] = self.m*(32 if self.stats['refinements']<20 else 1)
        super().init(stage,initial)

    def star(self,j):
        return list(self.clk.by_level[j])

    def settle(self,hits):
        requests,new = self.updates(hits)
        if not requests:
            return
        self.clk.pending.update(new)
        gone = new.keys()
        g = self.gradient
        for j,L in enumerate(self.layers):
            L.edits += len(requests)
            if L.edits>self.limits[j]:
                self.stats['overflow'] += 1
                self.cnt[j:] = [0]*(self.depth-j)
                self.install(j)
                return
            requests,(gone,new) = L.publish(g,requests,gone,new)
            g = L.mass
        self.clk.install(self.layers,self.depth)

    def audit(self):
        super().audit()
        edges = self.edges
        tree = {}
        assert self.clk.b.edges==edges
        for j,L in enumerate(self.layers):
            assert L.project.edges==L.atoms(edges)
            assert L.tab.edges==L.project.out
            assert pairs(L.out)==pairs({k:(L.rep[u],L.rep[v],w) for k,(u,v,w) in edges.items()})
            for e in L.f.cap.keys()-L.f.cut:
                tree[j,e] = (L.V[e],L.V[L.f.par[e]])
            edges = L.out
        roots = sorted(self.layers[-1].mass)
        for x in roots[1:]:
            tree[self.depth,x] = (roots[0],x)
        assert tree==self.clk.b.tree


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    if sys.argv[1:]==['--triangle']:
        args = 3,[(0,1,4),(1,2,2),(0,2,1)],109
        expected = (3,[2,2,1],{0,1})
    else:
        assert not sys.argv[1:]
        args = 2,[(0,1,3)],111
        expected = (3,[3],{0})
    result,stats = base.solve(*args,Delta)
    assert result==expected
    assert stats['probes']==stats['marks']+2*stats['reported']
    assert stats['pieces']==stats['blocks']+stats['boundary']
    assert all(stats[k] for k in ('move0','move1','move2','overflow','weight','reverse',
                                  'redraw0','redraw1','0_degree_scans','1_degree_scans'))
