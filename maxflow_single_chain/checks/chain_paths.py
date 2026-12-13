"""Small-parameter, arbitrary-depth M160 + M162 forest solver.

Actual candidate lookup, propagation and potential updates use the selector
and a single global basis. Slow full-state audits and the tiny diagnostic
M136 tables are outside the claimed asymptotic implementation.
"""
from collections import Counter
from random import Random
import sys

from chain_boundary import SparseClock
from chain_frozen import Stage, base
from chain_snapshot import width
from cones import loads
from paths import Selector


def install_tree(n, graph, tree, g):
    # Fundamental loads depend only on endpoint pairs. A different
    # parallel ID gives the same fundamental cut.
    ids = {(min(u,v),max(u,v)):i for i,(u,v,_) in enumerate(graph)}
    route = [ids[min(u,v),max(u,v)] for u,v in tree]
    cap = loads(n,graph,route)
    adj = [[] for _ in range(n)]
    for e in route:
        u,v,_ = graph[e]
        adj[u].append((v,e))
        adj[v].append((u,e))
    par = [None]*n
    u = {}
    todo = [0]
    for v in todo:
        for w,e in adj[v]:
            if w != par[v]:
                todo.append(w)
                par[w],u[w] = v,cap[e]
    assert len(todo)==n
    return Selector(par,u,g,base.J)


class Layer:
    refresh = Stage.refresh

    def __init__(self,g,edges,rng,stats,level):
        self.stats = stats
        self.key = str(level)+'_'
        self.active = stats[self.key+'dense'] < 72
        self.pool = {}
        self.V = sorted(g)
        self.idx = {v:i for i,v in enumerate(self.V)}
        graph = tuple((self.idx[a],self.idx[b],w) for a,b,w in edges.values())
        tree,skip = rng.choice(base.build_family(len(g),graph,True,True))
        stats['samples'] += 1
        f = self.f = install_tree(len(g),graph,tree,[g[v] for v in self.V])
        for x,y in skip:
            f.mark(x)
            f.mark(y)
        self.edits = 0
        self.g = g.copy()
        self.edges = edges.copy()
        self.rep = {v:self.V[f.rep[i]] for i,v in enumerate(self.V)}
        self.mass = {self.V[r]:z for r,z in f.mass.items()}
        self.refresh(edges)

    def activate(self,g,requests):
        self.changed,self.retired = set(),[]
        f = self.f
        # Collect old images before the first insertion.
        old = {self.rep[x] for x in requests if x in self.rep}
        reply = set(old)
        for x in sorted(requests):
            if x in self.idx:
                i = self.idx[x]
                moved,born,cut = f.mark(i)
                self.retired.extend(cut)
                self.stats['moved'] += len(moved)
                self.stats['activated'] += len(born)
                for y in moved:
                    self.changed.add(self.V[y])
                    self.rep[self.V[y]] = self.V[f.rep[y]]
                reply.update(self.V[y] for y in born)
                f.add_root_mass(i,g[x]-self.g[x])
            else:
                # Fresh points stay independent for this installation.
                self.rep[x] = x
                reply.add(x)
            self.g[x] = g[x]
        assert self.g==g
        for x in reply:
            self.mass[x] = f.mass[self.idx[x]] if x in self.idx else g[x]
        return reply

    def sync(self,g,edges,requests):
        reply = self.activate(g,requests)
        self.edges = edges.copy()
        self.refresh(edges)
        return reply

    def selected(self):
        hit = self.f.best()
        if hit is None:
            return None
        e,v,z,c = hit
        return e,self.V[v],z,c


class BasisClock(SparseClock):
    def install(self, levels, reset):
        # Same interface as BlockClock. Track basis changes explicitly
        # here to avoid constructing any root-free side in this solver.
        tree = {}
        for j,L in enumerate(levels):
            for e in L.f.cap:
                if e not in L.f.cut:
                    tree[j,e] = (L.V[e], L.V[L.f.par[e]])
        roots = sorted(levels[-1].mass)
        for x in roots[1:]:
            tree[len(levels),x] = (roots[0],x)
        self.set_basis(len(levels[0].V),tree,levels[0].edges)


class Solver(base.Chain):
    clock_type = BasisClock
    layer_type = Layer
    depth = 2

    def __init__(self,*args):
        super().__init__(*args)
        self.shifts = Random(117)
        self.limits = tuple(max(8,40-8*i) for i in range(self.depth))

    def init(self,stage,initial=None):
        self.scale = 1<<(48*self.l+stage)
        self.h = [self.f(i) for i in range(self.m)] if initial is None else initial.copy()
        self.edges = {i:(a,b,base.up(self.h[i])) for i,(a,b,_) in enumerate(self.c)}
        self.gradient = self.demand()
        self.layers = []
        self.clk = self.clock_type(self.m,self.T,self.stats)
        self.cnt = [0]*self.depth
        self.install(0)
        self.clk.offset = self.y.copy()
        self.clk.b.rng = self.shifts
        self.audit()

    def install(self,j):
        self.layers = self.layers[:j]
        for i in range(j,self.depth):
            g,edges = (self.layers[-1].mass,self.layers[-1].out) if i else (self.gradient,self.edges)
            self.layers.append(self.layer_type(g,edges,self.rng,self.stats,i))
        self.clk.install(self.layers,j)

    def point(self,v):
        return self.clk.offset[v]+self.clk.b.current.node[v].value()

    def read(self):
        return {v:self.point(v) for v in self.V}

    def query(self):
        for j,L in enumerate(self.layers):
            hit = L.selected()
            if hit is not None:
                e,v,z,c = hit
                return [(j,e,v,c,z)]
        return self.terminal()

    def terminal(self):
        g = self.layers[-1].mass
        ids = sorted(g)
        options = []
        for mask in range(1,1<<(len(ids)-1)):
            S = {v for i,v in enumerate(ids) if mask>>i&1}
            z = sum(g[v] for v in S)
            c = width(self.layers[-1].out,S)
            if base.J*abs(z)>c:
                options.append((self.depth,None,S,c,z))
        return options

    def star(self,j):
        return [k for k in self.clk.b.tree if k[0]==j]

    def move(self,option):
        j,e,v,c,z = option
        eta = self.T**2//(8*base.J*c)
        assert eta>0 and base.J*abs(z)>c>0
        delta = eta if z>0 else -eta
        b = self.clk.b
        if j<self.depth:
            # v lies in the desired piece even when the static child does not.
            self.stats['reverse'] += v!=b.tree[j,e][0]
            hits = b.move([(j,e)],[(v,delta)])
        else:
            self.stats['double'] += all(L.active for L in self.layers)
            hits = b.move(self.star(j),[(x,delta) for x in v])
        self.stats['move'+str(j)] += 1
        # Independent explicit audit of the actual piece moved by the tour.
        y = self.read()
        S = {x for x in self.V if y[x]!=self.y[x]}
        assert all(y[x]-self.y[x]==delta for x in S)
        assert sum(self.gradient[x] for x in S)==z and width(self.edges,S)<=c
        self.y = y
        self.settle(hits)
        self.audit()

    def updates(self,hits):
        requests,changes = set(),{}
        for e in sorted(hits):
            a,b,c = self.c[e]
            y = {a:self.point(a),b:self.point(b)}
            val = self.f(e,y)
            d = val-self.h[e]
            if 64*base.J*abs(d)>self.h[e]:
                self.h[e] = val
                self.gradient[a] -= d
                self.gradient[b] += d
                requests.update((a,b))
                if base.up(val)!=self.edges[e][2]:
                    self.edges[e] = (a,b,base.up(val))
                    self.stats['weight'] += 1
                    changes[e] = self.edges[e]
        return requests,changes

    def settle(self,hits):
        requests,_ = self.updates(hits)
        if not requests:
            return
        g,edges = self.gradient,self.edges
        for j,L in enumerate(self.layers):
            L.edits += len(requests)
            if L.edits>self.limits[j]:
                self.stats['overflow'] += 1
                self.cnt[j:] = [0]*(self.depth-j)
                self.install(j)
                return
            requests = L.sync(g,edges,requests)
            g,edges = L.mass,L.out
        self.clk.install(self.layers,self.depth)

    def failure(self):
        assert not self.query()
        for j in reversed(range(self.depth)):
            if self.rng.randrange(1<<(base.K-self.cnt[j]))==0:
                self.stats['promote'] += 1
                continue
            self.stats['redraw'+str(j)] += 1
            self.cnt[j] += 1
            self.cnt[j+1:] = [0]*(self.depth-j-1)
            self.install(j)
            self.audit()
            return False
        return True

    def audit(self):
        assert self.read()==self.y and self.gradient==self.demand()
        self.assert_state()
        g = self.gradient
        for L in self.layers:
            assert g==L.g
            projected = Counter()
            for v,z in g.items():
                projected[L.rep[v]] += z
            assert dict(projected)==L.mass
            g = L.mass


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    if sys.argv[1:]==['--triangle']:
        args = 3,[(0,1,4),(1,2,2),(0,2,1)],109
        expected = (3,[2,2,1],{0,1})
    else:
        assert not sys.argv[1:]
        args = 2,[(0,1,3)],111
        expected = (3,[3],{0})
    result,stats = base.solve(*args,Solver)
    assert result==expected
    assert stats['probes']==stats['marks']+2*stats['reported']
    assert stats['pieces']==stats['blocks']+stats['boundary']
