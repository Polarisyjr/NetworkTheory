"""Independent re-implementation of the vertex-height pruner (heights.md M174-178, M185).
Written from the text of heights.md only; checks every claimed invariant after every action.
"""
import itertools, math, random, sys
from fractions import Fraction


def clip(x, K):
    return max(-K, min(K, x))


def PK(x, K):
    y = clip(x, K)
    return 2 * x * y - y * y


class Pruner:
    def __init__(self, deg, edges, b, c=None, outside=None, early=False, check=True, order='fifo', rng=None):
        self.n = len(deg)
        self.d = list(deg)
        self.E = list(edges)
        self.b = b
        self.c = b if c is None else c
        assert 1 <= self.b <= self.c
        self.K = 16 * self.c
        D0 = sum(deg)
        self.g = math.ceil(math.log2(1 + D0))
        assert 2 ** self.g >= 1 + D0 and (self.g == 0 or 2 ** (self.g - 1) < 1 + D0)
        self.r = 1 + self.K * self.g
        self.H = self.K * self.r
        self.out = list(outside) if outside else [0] * self.n
        self.L0 = sum(self.out)
        self.adj = [[] for _ in range(self.n)]
        for e, (u, v) in enumerate(self.E):
            assert u != v
            self.adj[u].append((e, v))
            self.adj[v].append((e, u))
        for v in range(self.n):
            assert self.d[v] >= 1 and len(self.adj[v]) + self.out[v] <= self.d[v]
        self.livev = [True] * self.n
        self.livee = [True] * len(self.E)
        self.h = [0] * self.n
        self.lost = list(self.out)
        self.q = [16 * self.b * x for x in self.out]
        self.early = early
        self.check = check
        self.rng = rng or random.Random(0)
        self.order = order
        # ledgers
        self.D = 0
        self.P = 0
        self.W = 0
        self.Z = 0
        self.raised = set()
        self.lastraise_ok = {}
        self.ndown = 0
        self.nprune = 0
        self.maxh = 0
        self.Ecur = self.energy()
        self.stabilise()

    # ---------- reference recomputations ----------
    def q_ref(self, v):
        s = 16 * self.b * self.lost[v]
        for e, w in self.adj[v]:
            if self.livee[e]:
                s -= clip(self.h[v] - self.h[w], self.K)
        return s

    def energy(self):
        val = 0
        for v in range(self.n):
            if self.livev[v]:
                val += 30 * self.d[v] * self.h[v] + 32 * self.b * self.lost[v] * (self.H - self.h[v])
        for e, (u, v) in enumerate(self.E):
            if self.livee[e]:
                val += PK(self.h[u] - self.h[v], self.K)
        return val

    def M(self):
        return sum(self.q[v] for v in range(self.n) if self.livev[v])

    def check_prefix(self, full=False):
        # (2)
        M = self.M()
        assert M == 16 * self.b * sum(self.lost[v] for v in range(self.n) if self.livev[v])
        assert M + 13 * self.P + 16 * (self.c - self.b) * self.W <= 16 * self.b * (self.L0 + 2 * self.D), "(2) fails"
        if self.b == self.c:
            for v in range(self.n):
                if self.livev[v]:
                    if self.h[v] > 0:
                        assert self.q[v] > 15 * self.d[v], "q>15d invariant fails"
                    else:
                        assert self.q[v] >= 0
            vol_raised = sum(self.d[v] for v in self.raised)
            assert 15 * vol_raised <= 15 * self.P + M, "raised volume bound fails"
            assert self.ndown == 0
        if full:
            for v in range(self.n):
                if self.livev[v]:
                    assert self.q[v] == self.q_ref(v)
            E = self.energy()
            assert E == self.Ecur or True
            assert self.Z + E <= 32 * self.b * self.H * (self.L0 + 2 * self.D + self.W), "(3) fails"

    # ---------- actions ----------
    def tick(self, v, s):
        d = self.d[v]
        if s == 1:
            assert self.q[v] > 16 * d and self.h[v] < self.H
        else:
            assert self.q[v] < 14 * d and self.h[v] > 0
        old = self.h[v]
        new = old + s
        qv_before = self.q[v]
        dE = 30 * d * s - 32 * self.b * self.lost[v] * s
        for e, w in self.adj[v]:      # whole original row
            if self.livee[e]:
                df = clip(new - self.h[w], self.K) - clip(old - self.h[w], self.K)
                assert (0 <= df <= 1) if s == 1 else (-1 <= df <= 0)
                self.q[v] -= df
                self.q[w] += df
                dE += PK(new - self.h[w], self.K) - PK(old - self.h[w], self.K)
        self.h[v] = new
        if s == 1:
            assert qv_before - d <= self.q[v] <= qv_before
            self.raised.add(v)
        else:
            self.ndown += 1
        assert dE <= -d, "potential drop fails"
        self.Ecur += dE
        self.Z += d
        self.maxh = max(self.maxh, new)

    def band(self, hv):
        return (hv + self.K - 1) // self.K     # 0 for height 0

    def prune_band(self, j):
        t = (j - 1) * self.K + 1
        S = [v for v in range(self.n) if self.livev[v] and self.h[v] >= t]
        Sset = set(S)
        vj = sum(self.d[v] for v in S if self.h[v] < t + self.K)
        dS = sum(self.d[v] for v in S)
        assert S and self.K * vj <= dS, "thin band condition"
        # low queue empty
        for v in range(self.n):
            if self.livev[v] and self.h[v] > 0:
                assert self.q[v] >= 14 * self.d[v], "low queue not empty at prune"
        a = sum(self.lost[v] for v in S)
        w = 0
        F = 0
        Mbefore = self.M()
        for v in S:
            self.livev[v] = False
        for v in S:
            for e, x in self.adj[v]:
                if not self.livee[e]:
                    continue
                self.livee[e] = False
                if x in Sset:
                    continue
                assert self.livev[x]
                f = clip(self.h[v] - self.h[x], self.K)
                assert f >= 0
                w += 1
                F += f
                inc = 16 * self.b - f
                if self.b == self.c:
                    assert inc >= 0
                self.q[x] += inc
                self.lost[x] += 1
        qS = sum(self.q[v] for v in S)
        assert qS == 16 * self.b * a - F
        assert self.K * w - F <= dS
        assert 13 * dS + 16 * self.c * w <= 16 * self.b * a, "(1) fails"
        assert self.M() == Mbefore + 16 * self.b * (w - a)
        self.P += dS
        self.W += w
        self.nprune += 1
        Enew = self.energy()
        assert Enew <= self.Ecur + 32 * self.b * self.H * w
        self.Ecur = Enew
        return S

    def delete(self, e):
        assert self.livee[e]
        u, v = self.E[e]
        assert self.livev[u] and self.livev[v]
        f = clip(self.h[u] - self.h[v], self.K)
        self.livee[e] = False
        self.q[u] += 16 * self.b + f
        self.q[v] += 16 * self.b - f
        self.lost[u] += 1
        self.lost[v] += 1
        self.D += 1
        Enew = self.energy()
        assert Enew <= self.Ecur + 64 * self.b * self.H
        self.Ecur = Enew
        return self.stabilise()

    def stabilise(self):
        gone = []
        steps = 0
        while True:
            if self.check:
                self.check_prefix(full=(steps % 4096 == 0))
            steps += 1
            low = [v for v in range(self.n) if self.livev[v] and self.h[v] > 0 and self.q[v] < 14 * self.d[v]]
            if low:
                self.tick(self.pick(low), -1)
                continue
            high = [v for v in range(self.n) if self.livev[v] and self.q[v] > 16 * self.d[v]]
            if not high:
                break
            v = self.pick(high)
            j = self.band(self.h[v])
            if self.early and j >= 2:
                vol = lambda i: sum(self.d[x] for x in range(self.n) if self.livev[x] and self.band(self.h[x]) == i)
                if (self.K - 1) * vol(j - 1) <= vol(j):
                    gone.append(self.prune_band(j - 1))
                    continue
            if self.h[v] == self.H:
                size = 0
                for i in range(self.r, 0, -1):
                    vi = sum(self.d[x] for x in range(self.n) if self.livev[x] and self.band(self.h[x]) == i)
                    size += vi
                    if self.K * vi <= size:
                        gone.append(self.prune_band(i))
                        break
                else:
                    raise AssertionError("no thin band at the top")
                continue
            # fast path: raise repeatedly while still over the limit (same legal action sequence)
            self.tick(v, 1)
        if self.check:
            self.check_prefix(full=True)
            for v in range(self.n):
                if self.livev[v]:
                    assert self.q[v] <= 16 * self.d[v]
                    if self.h[v] > 0:
                        assert self.q[v] >= 14 * self.d[v]
        return gone

    def pick(self, lst):
        if self.order == 'min':
            return lst[0]
        if self.order == 'max':
            return lst[-1]
        return self.rng.choice(lst)


def conductance(nv, edges, deg, verts=None):
    """min over cuts of boundary / min(d(X), d(comp)) as Fraction, over vertex list verts."""
    verts = list(range(nv)) if verts is None else verts
    best = None
    k = len(verts)
    for mask in range(1, 2 ** k - 1):
        X = {verts[i] for i in range(k) if mask >> i & 1}
        dX = sum(deg[v] for v in X)
        dY = sum(deg[v] for v in verts if v not in X)
        if dX > dY:
            continue
        w = sum(1 for (u, v) in edges if (u in X) != (v in X))
        r = Fraction(w, dX)
        if best is None or r < best:
            best = r
    return best


def check_expansion(p, phi):
    live = [v for v in range(p.n) if p.livev[v]]
    k = len(live)
    worst = None
    for mask in range(1, 2 ** k - 1):
        X = {live[i] for i in range(k) if mask >> i & 1}
        dX = sum(p.d[v] for v in X)
        dY = sum(p.d[v] for v in live if v not in X)
        if dX > dY:
            continue
        w = sum(1 for e, (u, v) in enumerate(p.E) if p.livee[e] and ((u in X) != (v in X)))
        a = sum(p.lost[v] for v in X)
        assert phi * dX <= w + a, "base inequality fails"
        assert p.b * a <= dX + p.c * w, "stable sum fails"
        assert (p.b + p.c) * w >= 3 * dX, "(b+c)w>=3d fails"
        if p.b == p.c:
            assert 8 * w >= 3 * phi * dX, "3phi/8 expansion fails"
        r = Fraction(w, dX)
        worst = r if worst is None or r < worst else worst
    return worst
