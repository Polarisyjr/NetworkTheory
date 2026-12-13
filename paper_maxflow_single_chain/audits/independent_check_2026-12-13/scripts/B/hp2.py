"""Faster variant of hp.py: parallel edges between the same pair are aggregated into a live
multiplicity (semantically identical to scanning each parallel edge; each parallel edge still counts
once in q, in the potential and in the degree).  Used to reach regimes d >> b where pruning is partial.
"""
import math, random, sys, time
from fractions import Fraction


def clip(x, K):
    return max(-K, min(K, x))


def PK(x, K):
    y = clip(x, K)
    return 2 * x * y - y * y


class Pruner2:
    def __init__(self, deg, mult, b, c=None, outside=None, early=False, rng=None, every=257):
        n = self.n = len(deg)
        self.d = list(deg)
        self.m = [row[:] for row in mult]          # live multiplicities, symmetric, zero diagonal
        self.b = b
        self.c = c or b
        self.K = K = 16 * self.c
        D0 = sum(deg)
        self.g = D0.bit_length()
        self.r = 1 + K * self.g
        self.H = K * self.r
        self.out = list(outside) if outside else [0] * n
        self.L0 = sum(self.out)
        for v in range(n):
            assert sum(self.m[v]) + self.out[v] <= self.d[v] and self.m[v][v] == 0
        self.live = [True] * n
        self.h = [0] * n
        self.lost = list(self.out)
        self.q = [16 * b * x for x in self.out]
        self.early = early
        self.rng = rng or random.Random(0)
        self.every = every
        self.D = self.P = self.W = self.Z = 0
        self.nprune = self.ntop = self.ndown = 0
        self.raised = set()
        self.maxh = 0
        self.steps = 0
        self.stabilise()

    def q_ref(self, v):
        s = 16 * self.b * self.lost[v]
        for w in range(self.n):
            if self.m[v][w]:
                s -= self.m[v][w] * clip(self.h[v] - self.h[w], self.K)
        return s

    def energy(self):
        val = 0
        for v in range(self.n):
            if self.live[v]:
                val += 30 * self.d[v] * self.h[v] + 32 * self.b * self.lost[v] * (self.H - self.h[v])
                for w in range(v + 1, self.n):
                    if self.m[v][w]:
                        val += self.m[v][w] * PK(self.h[v] - self.h[w], self.K)
        return val

    def Mass(self):
        return sum(self.q[v] for v in range(self.n) if self.live[v])

    def check_prefix(self, full):
        M = self.Mass()
        assert M + 13 * self.P + 16 * (self.c - self.b) * self.W <= 16 * self.b * (self.L0 + 2 * self.D), "(2)"
        if self.b == self.c:
            for v in range(self.n):
                if self.live[v]:
                    assert (self.q[v] > 15 * self.d[v]) if self.h[v] > 0 else (self.q[v] >= 0), "q>15d"
            assert 15 * sum(self.d[v] for v in self.raised) <= 15 * self.P + M, "raised volume"
            assert self.ndown == 0
            assert 13 * self.Z <= 16 * self.b * self.H * (self.L0 + 2 * self.D)
        if full:
            assert M == 16 * self.b * sum(self.lost[v] for v in range(self.n) if self.live[v])
            for v in range(self.n):
                if self.live[v]:
                    assert self.q[v] == self.q_ref(v)
            assert self.Z + self.energy() <= 32 * self.b * self.H * (self.L0 + 2 * self.D + self.W), "(3)"

    def tick(self, v, s):
        K, h = self.K, self.h
        old = h[v]
        new = old + s
        tot = 0
        for w in range(self.n):
            mw = self.m[v][w]
            if mw:
                x = old - h[w]
                df = clip(x + s, K) - clip(x, K)
                if df:
                    self.q[w] += mw * df
                    tot += mw * df
        if s == 1:
            assert 0 <= tot <= self.d[v]
            self.raised.add(v)
        else:
            assert -self.d[v] <= tot <= 0
            self.ndown += 1
        self.q[v] -= tot
        h[v] = new
        self.Z += self.d[v]
        if new > self.maxh:
            self.maxh = new

    def band(self, x):
        return (x + self.K - 1) // self.K

    def bandvol(self):
        vol = {}
        for x in range(self.n):
            if self.live[x] and self.h[x] > 0:
                j = self.band(self.h[x])
                vol[j] = vol.get(j, 0) + self.d[x]
        return vol

    def prune_band(self, j):
        K = self.K
        t = (j - 1) * K + 1
        S = [v for v in range(self.n) if self.live[v] and self.h[v] >= t]
        vj = sum(self.d[v] for v in S if self.h[v] < t + K)
        dS = sum(self.d[v] for v in S)
        assert S and K * vj <= dS
        for v in range(self.n):
            if self.live[v] and self.h[v] > 0:
                assert self.q[v] >= 14 * self.d[v]
        a = sum(self.lost[v] for v in S)
        qS = sum(self.q[v] for v in S)
        Mb = self.Mass()
        Eb = self.energy()
        w = F = 0
        for v in S:
            self.live[v] = False
        for v in S:
            for x in range(self.n):
                mw = self.m[v][x]
                if not mw:
                    continue
                self.m[v][x] = self.m[x][v] = 0
                if not self.live[x]:
                    continue
                f = clip(self.h[v] - self.h[x], K)
                assert f >= 0
                w += mw
                F += mw * f
                self.q[x] += mw * (16 * self.b - f)
                self.lost[x] += mw
        assert qS == 16 * self.b * a - F and K * w - F <= dS
        assert 13 * dS + 16 * self.c * w <= 16 * self.b * a, "(1)"
        assert self.Mass() == Mb + 16 * self.b * (w - a)
        assert self.energy() <= Eb + 32 * self.b * self.H * w
        self.P += dS
        self.W += w
        self.nprune += 1
        return S

    def delete(self, u, v):
        assert self.live[u] and self.live[v] and self.m[u][v] > 0
        f = clip(self.h[u] - self.h[v], self.K)
        Eb = self.energy()
        self.m[u][v] -= 1
        self.m[v][u] -= 1
        self.q[u] += 16 * self.b + f
        self.q[v] += 16 * self.b - f
        self.lost[u] += 1
        self.lost[v] += 1
        self.D += 1
        assert self.energy() <= Eb + 64 * self.b * self.H
        return self.stabilise()

    def stabilise(self):
        gone = []
        n, d, q, h = self.n, self.d, self.q, self.h
        while True:
            self.steps += 1
            if self.steps % self.every == 0:
                self.check_prefix(self.steps % (self.every * 64) == 0)
            low = [v for v in range(n) if self.live[v] and h[v] > 0 and q[v] < 14 * d[v]]
            if low:
                self.tick(self.rng.choice(low), -1)
                continue
            high = [v for v in range(n) if self.live[v] and q[v] > 16 * d[v]]
            if not high:
                break
            v = self.rng.choice(high)
            j = self.band(h[v])
            if self.early and j >= 2:
                vol = self.bandvol()
                if (self.K - 1) * vol.get(j - 1, 0) <= vol[j]:
                    self.check_prefix(True)
                    gone.append(self.prune_band(j - 1))
                    self.check_prefix(True)
                    continue
            if h[v] == self.H:
                vol = self.bandvol()
                size = 0
                for i in range(self.r, 0, -1):
                    size += vol.get(i, 0)
                    if self.K * vol.get(i, 0) <= size:
                        self.check_prefix(True)
                        gone.append(self.prune_band(i))
                        self.check_prefix(True)
                        self.ntop += 1
                        break
                else:
                    raise AssertionError("no thin band at top")
                continue
            self.tick(v, 1)
        self.check_prefix(True)
        for v in range(n):
            if self.live[v]:
                assert q[v] <= 16 * d[v]
                if h[v] > 0:
                    assert q[v] >= 14 * d[v]
        return gone


def conductance_m(mult, deg, verts):
    best = None
    k = len(verts)
    for mask in range(1, 2 ** k - 1):
        X = [verts[i] for i in range(k) if mask >> i & 1]
        Y = [verts[i] for i in range(k) if not mask >> i & 1]
        dX = sum(deg[v] for v in X)
        dY = sum(deg[v] for v in Y)
        if dX > dY:
            continue
        w = sum(mult[u][v] for u in X for v in Y)
        r = Fraction(w, dX)
        best = r if best is None or r < best else best
    return best


def check_expansion(p, phi):
    live = [v for v in range(p.n) if p.live[v]]
    k = len(live)
    worst = None
    for mask in range(1, 2 ** k - 1):
        X = [live[i] for i in range(k) if mask >> i & 1]
        Y = [live[i] for i in range(k) if not mask >> i & 1]
        dX = sum(p.d[v] for v in X)
        if dX > sum(p.d[v] for v in Y):
            continue
        w = sum(p.m[u][v] for u in X for v in Y)
        a = sum(p.lost[v] for v in X)
        assert phi * dX <= w + a, "base"
        assert p.b * a <= dX + p.c * w, "stable"
        assert (p.b + p.c) * w >= 3 * dX
        if p.b == p.c:
            assert 8 * w >= 3 * phi * dX, "3phi/8"
        r = Fraction(w, dX)
        worst = r if worst is None or r < worst else worst
    return worst


def scenario(seed, n, base, cfac, early, strategy, pad='double', maxdel=None, verbose=False):
    rng = random.Random(seed)
    mult = [[0] * n for _ in range(n)]
    for u in range(n):
        for v in range(u + 1, n):
            k = rng.choice(base)
            mult[u][v] = mult[v][u] = k
    real = [sum(r) for r in mult]
    if max(real) == 0:
        return None
    Delta = max(real)
    deg = [2 * Delta] * n if pad == 'double' else [max(1, x) for x in real]
    phi = conductance_m(mult, deg, list(range(n)))
    if not phi:
        return None
    b = math.ceil(4 / phi)
    p = Pruner2(deg, mult, b, cfac * b, early=early, rng=rng)
    assert all(p.live)
    target = rng.randrange(n)
    minratio = None
    while True:
        pairs = [(u, v) for u in range(n) for v in range(u + 1, n) if p.m[u][v] > 0]
        if not pairs or (maxdel and p.D >= maxdel):
            break
        if strategy == 'random':
            u, v = rng.choice(pairs)
        elif strategy == 'vertex':
            row = [pr for pr in pairs if target in pr]
            if not row:
                assert not p.live[target], "drained vertex still live"
                target = rng.choice([x for pr in pairs for x in pr])
                continue
            u, v = rng.choice(row)
        else:
            half = set(range(n // 2))
            cr = [pr for pr in pairs if (pr[0] in half) != (pr[1] in half)]
            u, v = rng.choice(cr) if cr else rng.choice(pairs)
        p.delete(u, v)
        r = check_expansion(p, phi)
        if r is not None:
            q = r / phi
            minratio = q if minratio is None or q < minratio else minratio
        assert p.W <= p.P
    return dict(phi=str(phi), b=b, c=p.c, H=p.H, D=p.D, P=p.P, W=p.W, Z=p.Z, prunes=p.nprune, top=p.ntop,
                down=p.ndown, maxh=p.maxh, live=sum(p.live),
                min_w_over_phi_d=float(minratio) if minratio is not None else None,
                P_over_bD=round(p.P / (b * max(1, p.D)), 3))


if __name__ == '__main__':
    budget = float(sys.argv[1])
    mode = sys.argv[2]
    t0 = time.time()
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    agg = dict(runs=0, prunes=0, top=0, down=0, W=0)
    worst = None
    worstP = 0
    while time.time() - t0 < budget:
        seed += 1
        rng = random.Random(seed * 7919)
        n = rng.choice([4, 5, 6, 7])
        base = rng.choice([[8, 12, 16], [20], [0, 30, 40], [5, 50], [16, 16, 17], [64]])
        cfac = 1 if mode.startswith('eq') else rng.choice([2, 3])
        early = mode.endswith('early')
        strat = rng.choice(['random', 'vertex', 'cut'])
        res = scenario(seed, n, base, cfac, early, strat, maxdel=(None if early else 60))
        if res is None:
            continue
        agg['runs'] += 1
        for k in ('prunes', 'top', 'down', 'W'):
            agg[k] += res[k]
        if res['min_w_over_phi_d'] is not None:
            worst = res['min_w_over_phi_d'] if worst is None else min(worst, res['min_w_over_phi_d'])
        worstP = max(worstP, res['P_over_bD'])
        if agg['runs'] % 10 == 1:
            print(seed, n, base, strat, res, flush=True)
    print('SUMMARY', mode, agg, 'min w/(phi d)=', worst, 'max P/(bD)=', worstP, 'time', round(time.time() - t0, 1))
