"""Independent re-implementation (no repo code) of the first-cut reader.
Checks:
 (A) invariant  current-born == start-dead  (names+endpoints), dead records carry
     start endpoints and start potential difference, contracted dead graph is a tree,
     reconstruction from anchor equals true net change.
 (B) G1: for every arc, at every time, W*|z(now)-z(last read)| <= tau, under random
     and adversarial offsets, with edits (weight class changes), full reads,
     permanent tree exchanges with name reuse, bulk 'reinstalls'.
 (C) G2 exact expectation per block <= 4h/tau * sum_e W_e|x_e-y_e| <= 4h/tau * mass.
"""
import sys
from random import Random
from fractions import Fraction


def comps(n, edges):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for u, v in edges:
        a, b = find(u), find(v)
        if a != b:
            par[a] = b
    return [find(i) for i in range(n)]


class Window:
    def __init__(self, sim):
        self.anchor = sim.p[0]
        self.dead = {}
        self.born = set()
        self.changed = set()
        # audit-only data
        self.snap_p = list(sim.p)
        self.snap_tree = dict(sim.tree)
        self.mass = Fraction(0)       # sum over steps of sum_e W_e|delta z_e| (all arcs)
        assert len(sim.tree) == sim.n-1 and len(set(comps(sim.n, sim.tree.values()))) == 1


class Sim:
    def __init__(self, n, arcs, classes, horizon, tau, rng, chooser):
        self.n, self.rng, self.tau = n, rng, tau
        self.classes = classes
        self.h = horizon.bit_length()
        self.horizon = horizon
        self.p = [0]*n
        self.tree = {('t', i): (rng.randrange(i), i) for i in range(1, n)}
        self.arcs = dict(arcs)       # id -> (u,v,W)
        self.chooser = chooser
        self.stats = dict(blocks=0, reports=0, maxratio=Fraction(0), q=0, g2max=Fraction(0),
                          reuse=0, excl=0, expected=Fraction(0), massbound=Fraction(0))
        self.full_read()

    # ---- reader state
    def full_read(self):
        self.time = 0
        self.win = [Window(self) for _ in range(self.h)]
        self.read = {e: self.z(e) for e in self.arcs}

    def z(self, e):
        u, v, _ = self.arcs[e]
        return self.p[u]-self.p[v]

    # ---- tree ops, recorded in every open window
    def cut(self, name):
        u, v = self.tree.pop(name)
        g = self.p[u]-self.p[v]
        for w in self.win:
            if name in w.born:
                w.born.remove(name)
            else:
                assert name not in w.dead
                w.dead[name] = (u, v, g)
        return u, v

    def link(self, name, u, v):
        c = comps(self.n, self.tree.values())
        assert c[u] != c[v] and name not in self.tree
        self.tree[name] = (u, v)
        for w in self.win:
            assert name not in w.born
            w.born.add(name)

    def edit(self, e, W):
        u, v, _ = self.arcs[e]
        self.arcs[e] = (u, v, W)
        self.read[e] = self.z(e)
        for j, w in enumerate(self.win):
            if self.time % (1 << j):
                w.changed.add(e)

    # ---- one potential step
    def step(self, names, mag):
        saved = {}
        for nm in names:
            saved[nm] = self.cut(nm)
        c = comps(self.n, self.tree.values())
        delta = {}
        for r in sorted(set(c)):
            delta[r] = self.rng.randrange(-mag, mag+1)
        old = list(self.p)
        for v in range(self.n):
            self.p[v] += delta[c[v]]
        mass = sum(W*abs((self.p[u]-self.p[v])-(old[u]-old[v])) for u, v, W in self.arcs.values())
        for w in self.win:
            w.mass += mass
        for nm, (u, v) in saved.items():
            self.link(nm, u, v)
        self.time += 1
        assert self.time <= self.horizon
        hits = set()
        tz = (self.time & -self.time).bit_length()-1
        assert tz < self.h
        for level in range(tz+1):
            hits |= self.finish(level)
        for e in hits:
            self.read[e] = self.z(e)
        return hits

    def finish(self, level):
        w = self.win[level]
        n = self.n
        # (A1) invariant on edge sets
        keep_now = {(nm, uv) for nm, uv in self.tree.items() if nm not in w.born}
        keep_old = {(nm, uv) for nm, uv in w.snap_tree.items() if nm not in w.dead}
        assert keep_now == keep_old, (keep_now, keep_old)
        assert len(w.dead) == len(w.born)
        for nm, (u, v, g) in w.dead.items():
            assert w.snap_tree[nm] == (u, v)
            assert g == w.snap_p[u]-w.snap_p[v]
        # (A2) contracted structure is a tree; reconstruct
        c = comps(n, [uv for nm, uv in self.tree.items() if nm not in w.born])
        parts = set(c)
        q = len(w.dead)
        assert len(parts) == q+1
        adj = {r: [] for r in parts}
        for u, v, g in w.dead.values():
            assert c[u] != c[v]
            diff = (self.p[u]-self.p[v])-g
            adj[c[u]].append((c[v], -diff))
            adj[c[v]].append((c[u], diff))
        d = {c[0]: self.p[0]-w.anchor}
        stack = [c[0]]
        while stack:
            x = stack.pop()
            for y, ch in adj[x]:
                if y not in d:
                    d[y] = d[x]+ch
                    stack.append(y)
                else:
                    assert d[y] == d[x]+ch
        assert len(d) == q+1          # connected => tree (q edges, q+1 nodes)
        for v in range(n):
            assert d[c[v]] == self.p[v]-w.snap_p[v]
        # detection, brute force
        hits = set()
        length = 1 << level
        exp_block = Fraction(0)
        elig_mass = Fraction(0)
        for W in self.classes:
            cap = self.tau//(2*self.h*W)
            width = 1 << max(0, cap.bit_length()-1)
            assert self.tau < 4*self.h*W*width or width == 1 and self.tau <= 4*self.h*W
            assert width == 1 or W*width*2*self.h <= self.tau
            elig = [e for e, (u, v, We) in self.arcs.items() if We == W and e not in w.changed and u != v]

            def bich(j):
                return {e for e in elig
                        if (d[c[self.arcs[e][0]]]+j)//width != (d[c[self.arcs[e][1]]]+j)//width}
            table = [bich(j) for j in range(width)]
            # (C) exact expectation
            exp = Fraction(sum(len(t) for t in table), width)
            netmass = sum(W*abs(d[c[self.arcs[e][0]]]-d[c[self.arcs[e][1]]]) for e in elig)
            assert exp*self.tau <= 4*self.h*netmass
            exp_block += exp
            elig_mass += netmass
            j = self.chooser(self.rng, table)
            rep = table[j]
            # deterministic per-block fact used by G1
            for e in elig:
                if e not in rep:
                    dz = abs(d[c[self.arcs[e][0]]]-d[c[self.arcs[e][1]]])
                    assert dz < width and (width > 1 or dz == 0)
            hits |= rep
            self.stats['reports'] += len(rep)
        assert elig_mass <= w.mass, (elig_mass, w.mass)
        assert exp_block*self.tau <= 4*self.h*w.mass
        self.stats['expected'] += exp_block
        self.stats['massbound'] += Fraction(4*self.h)*w.mass/self.tau
        self.stats['blocks'] += 1
        self.stats['q'] += q
        self.stats['excl'] += len(w.changed)
        self.win[level] = Window(self)
        return hits

    def check_g1(self):
        for e, (u, v, W) in self.arcs.items():
            r = Fraction(W*abs(self.z(e)-self.read[e]), self.tau)
            assert r <= 1, (e, r, self.time)
            if r > self.stats['maxratio']:
                self.stats['maxratio'] = r


def rnd(rng, table):
    return rng.randrange(len(table))


def adversary(rng, table):
    # hide as much as possible
    best = min(len(t) for t in table)
    return rng.choice([j for j, t in enumerate(table) if len(t) == best])


def run(seed, n, m, horizon, tau, classes, chooser, steps, mag):
    rng = Random(seed)
    arcs = {}
    for i in range(m):
        u, v = rng.sample(range(n), 2)
        arcs[i] = (u, v, rng.choice(classes))
    s = Sim(n, arcs, classes, horizon, tau, rng, chooser)
    for it in range(steps):
        if s.time == horizon or rng.random() < 0.01:
            s.full_read()
        # permanent exchanges with name reuse (several times for the same name)
        if rng.random() < 0.4:
            nm = rng.choice(list(s.tree))
            for _ in range(rng.randrange(1, 4)):
                s.cut(nm)
                c = comps(n, s.tree.values())
                a = rng.randrange(n)
                b = rng.choice([x for x in range(n) if c[x] != c[a]])
                s.link(nm, a, b)
                s.stats['reuse'] += 1
        # bulk reinstall: tear down a random subset, relink with shuffled/reused/new names
        if rng.random() < 0.08:
            names = rng.sample(list(s.tree), rng.randrange(1, n))
            for nm in names:
                s.cut(nm)
            pool = names[:len(names)//2]+[('new', it, k) for k in range(len(names))]
            rng.shuffle(pool)
            while True:
                c = comps(n, s.tree.values())
                if len(set(c)) == 1:
                    break
                a = rng.randrange(n)
                b = rng.choice([x for x in range(n) if c[x] != c[a]])
                s.link(pool.pop(), a, b)
        # weight edits at the current time (may be exact left boundary of some levels)
        if rng.random() < 0.3:
            e = rng.randrange(m)
            s.edit(e, rng.choice(classes))
        k = rng.choice((1, 1, 1, 2, 3, n-1))
        names = rng.sample(list(s.tree), min(k, n-1))
        s.step(names, mag)
        s.check_g1()
    return s.stats


if __name__ == '__main__':
    tot = None
    for seed in range(int(sys.argv[1]) if len(sys.argv) > 1 else 40):
        rng = Random(seed*7919)
        n = rng.choice((2, 3, 5, 8, 13))
        horizon = rng.choice((1, 3, 7, 12, 31, 50))
        h = horizon.bit_length()
        classes = rng.choice(((1,), (1, 2, 4), (1, 8, 64)))
        tau = rng.choice((1, 5, 12, 40, 300, 4096))
        for chooser in (rnd, adversary):
            st = run(seed, n, 3*n, horizon, tau, classes, chooser, 400, rng.choice((1, 3, 20)))
            if tot is None:
                tot = dict(st)
            else:
                for k in st:
                    tot[k] = max(tot[k], st[k]) if k == 'maxratio' else tot[k]+st[k]
    print({k: (float(v) if isinstance(v, Fraction) else v) for k, v in tot.items()})
    print('ALL OK')
