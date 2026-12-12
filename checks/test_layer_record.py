"""Two physical levels. Check M231–234 against actual selector cuts and labels."""
from collections import Counter
from fractions import Fraction as F
from random import Random
from cones import cones, loads
from paths import Selector
from test_cone_record import verify


class Layer:
    def __init__(self,names,edges,g,rng):
        self.names = names
        self.n = n = len(names)
        self.edges = edges
        self.g = list(g)
        w = [rng.randrange(1,100) for _ in edges]
        records = []
        tree,_ = cones(n,edges,w,ranked=True,record=records.append)
        verify(n,edges,w,tree,records)
        cap = loads(n,edges,tree)
        adj = [[] for _ in names]
        for e in tree:
            u,v,_ = edges[e]
            adj[u].append((v,e))
            adj[v].append((u,e))
        par = [None]*n
        par[0] = 0
        self.labels = {}
        order = [0]
        for v in order:
            for u,e in adj[v]:
                if par[u] is None:
                    self.labels[u] = e
                    par[u] = v
                    order.append(u)
        par[0] = None
        self.cap = cap
        self.sel = Selector(par,{v:cap[e] for v,e in self.labels.items()},g,8)

    def differences(self,x):
        def delta(e):
            u,v,_ = self.edges[e]
            return x[self.names[u]]-x[self.names[v]]
        s = self.sel
        ans = {e:delta(e) for v,e in self.labels.items() if v not in s.cut}
        # Reorient every live component towards its current root.
        rep = {r:None for r in s.roots}
        todo = list(rep)
        amount = 0
        for u in todo:
            for v in s.adj[u]:
                k = v if s.par[v] == u else u
                if k not in s.cut and v not in rep:
                    rep[v] = u
                    todo.append(v)
                    amount += 2*s.cap[k]*abs(x[self.names[v]]-x[self.names[u]])
        assert len(rep) == self.n
        assert amount == sum(2*self.cap[e]*abs(z) for e,z in ans.items())
        return ans,amount

    def check(self,stats):
        s = self.sel
        live = set(self.labels)-s.cut
        sides = {}
        best = 0
        for k in sorted(live):
            v,z = s.descriptor(k)
            stats['reversed'] += v != k
            side = {v}
            for _ in range(self.n):
                for j in live-{k}:
                    if j in side or s.par[j] in side:
                        side.update((j,s.par[j]))
            assert not side & s.roots
            assert z == sum(self.g[v] for v in side)
            assert sum(c for a,b,c in self.edges if (a in side) != (b in side)) <= 2*s.cap[k]
            best = max(best,s.J*abs(z)-2*s.cap[k])
            sides[k] = side
        hit = s.best()
        if hit is None:
            assert best == 0
            stats['quiet'] += 1
        else:
            k,v,z,c = hit
            assert k in sides and v in sides[k] and best == s.J*abs(z)-c > 0
            stats['hit'] += 1
        return sides


def trial(n,rng,stats,quiet):
    edges = [(rng.randrange(i),i,1 << rng.randrange(4)) for i in range(1,n)]
    edges += [(*rng.sample(range(n),2),1 << rng.randrange(4)) for _ in range(n)]
    g = [0 if quiet else rng.randrange(-100,100) for _ in range(n)]
    g[0] -= sum(g)
    A = Layer(list(range(n)),edges,g,rng)
    for v in rng.sample(range(1,n),n//4):
        A.sel.mark(v)
    roots = sorted(A.sel.roots)
    r = [roots.index(v) for v in A.sel.rep]
    H = [(r[a],r[b],c) for a,b,c in edges if r[a] != r[b]]
    B = Layer(roots,H,[sum(g[j] for j,t in enumerate(r) if t==i)
                        for i in range(len(roots))],rng)
    layers = [A,B]
    x = [F(rng.randrange(-25,25),7) for _ in range(n)]
    start = [l.differences(x)[1] for l in layers]
    assert all(start)
    charges = [0,0]
    for t in range(n):
        before = [l.differences(x) for l in layers]
        if t%3 == 2:
            j = rng.randrange(B.n)
            B.sel.mark(j)
            for v,z in [(j,123),(0,-123)]:
                B.g[v] += z
                B.sel.add_root_mass(v,z)
                g[roots[v]] += z
                A.g[roots[v]] += z
                A.sel.add_root_mass(roots[v],z)
            assert B.g == [sum(g[u] for u in range(n) if r[u]==v) for v in range(B.n)]
        sides = [l.check(stats) for l in layers]
        kind = t%3
        target = None
        if kind<2 and sides[kind]:
            L = layers[kind]
            k = rng.choice(sorted(sides[kind]))
            target = (kind,L.labels[k])
            side = sides[kind][k]
            S = side if kind==0 else {u for u in range(n) if r[u] in side}
            step = F(1,8*L.sel.J*2*L.sel.cap[k])
            stats['local'+str(kind)] += 1
        else:
            S = {u for u in range(n) if B.sel.rep[r[u]] == 0}
            step = F(1,17)
            stats['terminal'] += 1
        for v in S:
            x[v] += step
        changed = []
        for i,L in enumerate(layers):
            new,amount = L.differences(x)
            old,_ = before[i]
            assert new.keys() <= old.keys()
            for e,v in new.items():
                if old[e] != v:
                    changed.append((i,e))
                    charge = 2*L.cap[e]*abs(old[e]-v)
                    assert charge == F(1,8*L.sel.J)
                    charges[i] += charge
            assert amount <= start[i]+charges[i]
        assert changed == ([] if target is None else [target])
        assert sum(charges) <= F(t+1,64)
    assert sum(charges) <= len(edges)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rng = Random(234)
    stats = Counter()
    for n in range(12,31):
        for quiet in (False,True):
            trial(n,rng,stats,quiet)
    assert min(stats.values())>0
    print('two-level moves and selector checks',sorted(stats.items()))
