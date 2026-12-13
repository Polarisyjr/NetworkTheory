"""Independent re-implementation of unit_prune.md (integer unit pushes), with all claimed invariants
asserted after every primitive action. Also checks port replication bounds of butterfly.md section 1."""
import math, random, sys, time
from fractions import Fraction


class Unit:
    def __init__(self, deg, edges, b, rng):
        self.n = n = len(deg)
        self.d = list(deg)
        self.E = list(edges)
        self.b = b
        self.H = 8 * b * (1 + math.ceil(math.log2(2 + sum(deg))))
        self.adj = [[] for _ in range(n)]
        for e, (u, v) in enumerate(edges):
            self.adj[u].append((e, v, 1))
            self.adj[v].append((e, u, -1))
        self.f = [0] * len(edges)            # flow from E[e][0] to E[e][1]
        self.le = [True] * len(edges)
        self.lv = [True] * n
        self.h = [0] * n
        self.q = [0] * n
        self.lost = [0] * n
        self.ptr = [0] * n
        self.D = self.P = self.pushes = self.relabels = self.nprune = 0
        self.rng = rng
        self.sumhq_budget = 0

    def M(self):
        return sum(self.q[v] for v in range(self.n) if self.lv[v])

    def inv(self, full=False):
        M = self.M()
        assert 4 * M + 3 * self.P <= 8 * self.b * self.D, "4M+3P<=8bD"
        for v in range(self.n):
            if self.lv[v]:
                assert self.q[v] >= 0
                if self.h[v] > 0:
                    assert self.q[v] >= self.d[v], "positive height q>=d"
        if full:
            for v in range(self.n):
                if not self.lv[v]:
                    continue
                s = self.b * self.lost[v]
                for e, w, sg in self.adj[v]:
                    if self.le[e]:
                        assert self.lv[w] and abs(self.f[e]) <= self.b
                        s -= sg * self.f[e]
                        # residual direction v->w (f_vw < b) needs h_v <= h_w + 1
                        if sg * self.f[e] < self.b:
                            assert self.h[v] <= self.h[w] + 1, "height constraint"
                assert s == self.q[v]
                assert self.q[v] <= self.b * self.d[v]
            assert self.pushes <= self.H * self.b * (self.P + M) + 2 * self.H * self.b * self.D + self.H * self.P // 4 + 1

    def delete(self, e):
        u, v = self.E[e]
        assert self.le[e] and self.lv[u] and self.lv[v]
        self.le[e] = False
        self.q[u] += self.b + self.f[e]
        self.q[v] += self.b - self.f[e]
        self.lost[u] += 1
        self.lost[v] += 1
        self.D += 1
        self.stabilise()

    def stabilise(self):
        while True:
            self.inv()
            ex = [v for v in range(self.n) if self.lv[v] and self.q[v] > self.d[v]]
            if not ex:
                break
            u = self.rng.choice(ex)
            if self.h[u] == self.H:
                self.prune()
                continue
            pushed = False
            while self.ptr[u] < len(self.adj[u]):
                e, v, sg = self.adj[u][self.ptr[u]]
                if self.le[e] and self.h[u] == self.h[v] + 1 and sg * self.f[e] < self.b:
                    self.f[e] += sg
                    self.q[u] -= 1
                    self.q[v] += 1
                    self.pushes += 1
                    pushed = True
                    break
                self.ptr[u] += 1
            if not pushed:
                # claim: current-arc pointer never misses an admissible arc
                for e, v, sg in self.adj[u]:
                    assert not (self.le[e] and self.h[u] == self.h[v] + 1 and sg * self.f[e] < self.b), "cursor missed arc"
                self.h[u] += 1
                self.ptr[u] = 0
                self.relabels += 1
        self.inv(full=True)
        for v in range(self.n):
            if self.lv[v]:
                assert 0 <= self.q[v] <= self.d[v]

    def prune(self):
        b = self.b
        size = 0
        t = None
        for lev in range(self.H, 0, -1):
            vt = sum(self.d[v] for v in range(self.n) if self.lv[v] and self.h[v] == lev)
            size += vt
            if 8 * b * vt <= size:
                t = lev
                break
        assert t is not None, "no thin level"
        S = [v for v in range(self.n) if self.lv[v] and self.h[v] >= t]
        dS = sum(self.d[v] for v in S)
        qS = sum(self.q[v] for v in S)
        assert qS >= dS
        for v in S:
            self.lv[v] = False
        inc = 0
        for u in S:
            for e, v, sg in self.adj[u]:
                if not self.le[e]:
                    continue
                self.le[e] = False
                if self.lv[v]:
                    z = b - sg * self.f[e]
                    assert z >= 0
                    if self.h[u] > self.h[v] + 1:
                        assert z == 0
                    self.q[v] += z
                    self.lost[v] += 1
                    inc += z
        assert 4 * inc <= dS, "refill bound"
        self.P += dS
        self.nprune += 1


def conductance(n, edges, deg, verts):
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
        best = r if best is None or r < best else best
    return best


def expansion(p, phi):
    live = [v for v in range(p.n) if p.lv[v]]
    k = len(live)
    worst = None
    for mask in range(1, 2 ** k - 1):
        X = {live[i] for i in range(k) if mask >> i & 1}
        dX = sum(p.d[v] for v in X)
        if dX > sum(p.d[v] for v in live if v not in X):
            continue
        w = sum(1 for e, (u, v) in enumerate(p.E) if p.le[e] and ((u in X) != (v in X)))
        assert 8 * w >= 3 * phi * dX, "3phi/8 expansion (unit)"
        r = Fraction(w, dX) / phi
        worst = r if worst is None or r < worst else worst
    return worst


def main(budget):
    t0 = time.time()
    seed = 0
    agg = dict(runs=0, prunes=0, pushes=0, partial=0)
    worst = None
    while time.time() - t0 < budget:
        seed += 1
        rng = random.Random(seed)
        n = rng.choice([4, 5, 6, 7])
        mult = rng.choice([[1], [1, 2], [2, 3], [0, 3, 4], [4]])
        edges = []
        for u in range(n):
            for v in range(u + 1, n):
                edges += [(u, v)] * rng.choice(mult)
        real = [0] * n
        for u, v in edges:
            real[u] += 1
            real[v] += 1
        if not edges:
            continue
        Delta = max(real)
        deg = [2 * Delta] * n if rng.random() < .6 else [max(1, x) for x in real]
        phi = conductance(n, edges, deg, list(range(n)))
        if not phi:
            continue
        b = math.ceil(4 / phi)
        p = Unit(deg, edges, b, rng)
        strat = rng.choice(['random', 'vertex'])
        target = rng.randrange(n)
        while True:
            alive = [e for e in range(len(edges)) if p.le[e]]
            if not alive:
                break
            if strat == 'vertex':
                row = [e for e in alive if target in edges[e]]
                if not row:
                    assert not p.lv[target], "drained vertex survived (unit)"
                    target = rng.choice([x for e in alive for x in edges[e]])
                    continue
                e = rng.choice(row)
            else:
                e = rng.choice(alive)
            p.delete(e)
            r = expansion(p, phi)
            if r is not None:
                worst = r if worst is None or r < worst else worst
            if 0 < sum(p.lv) < n:
                agg['partial'] += 1
        agg['runs'] += 1
        agg['prunes'] += p.nprune
        agg['pushes'] += p.pushes
    print('UNIT SUMMARY', agg, 'min w/(phi d)', float(worst) if worst else None, 'time', round(time.time() - t0, 1))


def ports(trials=200000):
    rng = random.Random(5)
    worst_n = worst_D = 0
    for _ in range(trials):
        v = rng.randint(1, 30)
        degs = [rng.choice([1, 1, 2, 3, 5, 9, 40, 200]) for _ in range(v)]
        if sum(degs) % 2:
            degs[0] += 1
        p = sum(degs) // 2
        if p <= 4 * v:
            continue
        Delta = 1 << ((p // v).bit_length() - 1)
        assert Delta <= p / v < 2 * Delta
        copies = sum(-(-x // Delta) for x in degs)
        assert copies * Delta <= 2 * p + v * Delta
        assert copies <= 5 * v - 1
        assert 2 * Delta * copies <= 6 * p
        worst_n = max(worst_n, copies / v)
        worst_D = max(worst_D, 2 * Delta * copies / p)
    print('PORTS ok; max copies/v', worst_n, 'max D\'n\'/p\'', worst_D)


if __name__ == '__main__':
    ports()
    main(float(sys.argv[1]))
