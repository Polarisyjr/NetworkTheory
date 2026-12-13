"""Exhaustive-over-offsets G1 check, per arc.
Each (block, class) gets a fresh offset, so for one fixed arc the achievable report patterns are
exactly the products of per-block feasible outcomes: 'silent' feasible iff |net change| < width,
'reported' feasible iff |net change| >= 1 (blocks where the arc is excluded give no report).
For every feasible last-read time l and every r>l such that staying unreported on (l,r] is feasible,
assert W*|z(r)-z(l)| <= tau.  Moves/edits here do not depend on reports, so this is exhaustive."""
from random import Random
from fractions import Fraction
import sim1
from sim1 import Sim, comps

class Rec(Sim):
    def full_read(self):
        super().full_read()
        self.blocks = []            # (a, r, {arc: (eligible, |delta|, width)})
        self.zhist = [{e: self.z(e) for e in self.arcs}]
        self.edits = {e: [0] for e in self.arcs}
        self.whist = [{e: self.arcs[e][2] for e in self.arcs}]
    def edit(self, e, W):
        super().edit(e, W)
        self.edits[e].append(self.time)
        self.whist[self.time][e] = W
    def finish(self, level):
        w = self.win[level]
        a = self.time-(1 << level)
        info = {}
        for e, (u, v, W) in self.arcs.items():
            cap = self.tau//(2*self.h*W)
            width = 1 << max(0, cap.bit_length()-1)
            dz = abs((self.p[u]-self.p[v])-(w.snap_p[u]-w.snap_p[v]))
            info[e] = (e not in w.changed, dz, width)
        self.blocks.append((a, self.time, info))
        return super().finish(level)
    def step(self, names, mag):
        hits = super().step(names, mag)
        self.zhist.append({e: self.z(e) for e in self.arcs})
        self.whist.append({e: self.arcs[e][2] for e in self.arcs})
        return hits

def exhaustive(s):
    Tm = s.time
    worst = Fraction(0)
    for e in s.arcs:
        ends = {}
        for a, r, info in s.blocks:
            ends.setdefault(r, []).append(info[e])
        can_report = lambda t: any(el and dz >= 1 for el, dz, wd in ends.get(t, []))
        can_stay = lambda t: all((not el) or dz < wd for el, dz, wd in ends.get(t, []))
        ed = set(s.edits[e])
        for l in range(Tm):
            if not (l in ed or can_report(l)):
                continue
            for r in range(l+1, Tm+1):
                if not can_stay(r):
                    break
                W = s.whist[r-1][e] if False else s.whist[l][e]   # weight after the edits made at time l
                val = Fraction(W*abs(s.zhist[r][e]-s.zhist[l][e]), s.tau)
                assert val <= 1, (e, l, r, val)
                worst = max(worst, val)
                if r in ed:
                    break                    # edit at r forces a read; next baseline handled by l=r
    return worst

worst = Fraction(0)
for seed in range(400):
    rng = Random(1000+seed)
    n = rng.choice((2, 3, 4, 6))
    horizon = rng.choice((3, 7, 15, 31, 63))
    classes = rng.choice(((1,), (1, 2), (1, 4, 16)))
    h = horizon.bit_length()
    tau = rng.choice((2*h, 4*h, 8*h, 8*h+3, 64*h, 200))
    arcs = {}
    for i in range(2*n):
        u, v = rng.sample(range(n), 2)
        arcs[i] = (u, v, rng.choice(classes))
    s = Rec(n, arcs, classes, horizon, tau, rng, sim1.rnd)
    for it in range(horizon):
        if rng.random() < 0.3:
            nm = rng.choice(list(s.tree))
            s.cut(nm)
            c = comps(n, s.tree.values())
            a = rng.randrange(n)
            b = rng.choice([x for x in range(n) if c[x] != c[a]])
            s.link(nm, a, b)
        if rng.random() < 0.25:
            s.edit(rng.randrange(2*n), rng.choice(classes))
        s.step(rng.sample(list(s.tree), rng.randrange(1, n)), rng.choice((1, 2, 5)))
    worst = max(worst, exhaustive(s))
print('exhaustive G1 ok; worst W|dz|/tau =', float(worst))
