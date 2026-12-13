"""Independent re-implementation (referee) of the per-level forest maintenance
(M126 activation + M162 segments) and the M122 forwarding rule, with brute-force
checks of the frozen-cut claims.  Exact integer arithmetic only.

Checks after every batch, at every level i, for every retained tree edge e:
  (S1) brute-force rootless side X_e  ==  T_e xor T_f   (f = cut edge of e's segment, or empty)
  (S2) X_e contains no marked vertex of level i
  (S3) true current width of X_e in true quotient graph G_i  <= u_e + u_f <= 2 u_e
  (S4) current projected gradient of X_e == sigma * (b_e - b_f) with install-time subtree sums
  (S5) forest only loses edges, each component has exactly one marked vertex,
       marked set is LCA-closed, the cut edge of every virtual-tree path is the lexicographic minimum
  (S6) <= 4 new roots per request, all inside the requested point's old component
  (S7) root changes per vertex <= 2 floor(log2 n_i) + 1
  (S8) |A_i| <= T, |F_i| <= 4(i-1) T per batch
  (S9) union of retained edges of all levels + star on terminal roots is a spanning tree,
       and removing e leaves exactly p_i^{-1}(X_e) as one component
  (S10) telescoping identity  <g,x> = sum_i sum_e g_i(X_e) (x_child - x_parent) + <g_{l+1}, x>
        and X_{i+1} <= X_i + sum_e G_i(dX_e) |x_k - x_par(k)|
"""
import random, sys, math
from collections import defaultdict


class Level:
    def __init__(self, verts, dedges, grad, rng, n_exc):
        """verts: physical ids. dedges: list (a,b,w) explicit graph on verts (connected).
        grad: dict vertex-> install-time gradient (projected)."""
        self.rng = rng
        self.tree_verts = list(verts)
        self.tv = set(verts)
        n = len(verts)
        # random spanning tree of explicit graph (random DFS/BFS mix)
        adj = defaultdict(list)
        for a, b, w in dedges:
            if a != b:
                adj[a].append(b); adj[b].append(a)
        root = rng.choice(self.tree_verts)
        par = {root: None}
        frontier = [root]
        order = [root]
        while frontier:
            idx = rng.randrange(len(frontier)) if rng.random() < 0.5 else len(frontier) - 1
            u = frontier[idx]
            nb = [v for v in adj[u] if v not in par]
            if not nb:
                frontier.pop(idx); continue
            v = rng.choice(nb)
            par[v] = u; frontier.append(v); order.append(v)
        assert len(par) == n, "explicit graph must be connected"
        self.root = root; self.par = par
        self.children = defaultdict(list)
        for v in order[1:]:
            self.children[par[v]].append(v)
        # euler intervals
        self.tin = {}; self.tout = {}
        t = 0; stack = [(root, 0)]
        while stack:
            v, st = stack.pop()
            if st == 0:
                self.tin[v] = t; t += 1
                stack.append((v, 1))
                for c in self.children[v]:
                    stack.append((c, 0))
            else:
                self.tout[v] = t
        self.depth = {root: 0}
        for v in order[1:]:
            self.depth[v] = self.depth[par[v]] + 1
        # fundamental cut widths in the explicit install graph, subtree gradient sums
        self.u = {}
        self.b = {}
        for e in order[1:]:
            self.u[e] = sum(w for a, b, w in dedges if self.insub(a, e) != self.insub(b, e))
            self.b[e] = sum(grad[v] for v in self.tree_verts if self.insub(v, e))
        self.marked = {root}
        self.inH = {root}
        self.cut = set()
        self.seg_of = {}      # edge -> segment id
        self.segs = {}        # id -> [list of edges bottom->top, cut edge]
        self.nseg = 0
        self.extra = set()    # independent new roots (never in tree)
        self.nchanges = defaultdict(int)
        self.rep = {v: root for v in verts}
        self.install_cut = None
        # exceptional edges: mark both endpoints with the SAME request rule
        exc = rng.sample(order[1:], min(n_exc, n - 1)) if n > 1 else []
        self.exc = exc
        for e in exc:
            self.request(e); self.request(par[e])
        assert all(e in self.cut for e in exc)
        self.nchanges = defaultdict(int)   # count from install
        self.install_retained = set(order[1:]) - self.cut

    def insub(self, v, e):
        return self.tin[e] <= self.tin[v] < self.tout[e]

    def key(self, e):
        return (self.u[e], e)

    def atomic(self, x):
        """returns list of new roots"""
        if x in self.marked:
            return []
        path = []
        w = x
        while w not in self.inH:
            path.append(w); w = self.par[w]
        born = [x]
        if w not in self.marked:
            born.append(w)
            sid = self.seg_of[w]
            edges, f = self.segs.pop(sid)
            p = edges.index(w)
            assert 0 < p < len(edges)
            lo, hi = edges[:p], edges[p:]
            for part in (lo, hi):
                self.nseg += 1
                m = min(part, key=self.key)
                if f in part:
                    assert m == f, "old minimum must stay minimum of its sub-segment"
                else:
                    assert m not in self.cut
                    self.cut.add(m)
                self.segs[self.nseg] = [part, m]
                for e in part:
                    self.seg_of[e] = self.nseg
        if path:
            self.nseg += 1
            m = min(path, key=self.key)
            self.cut.add(m)
            self.segs[self.nseg] = [path, m]
            for e in path:
                self.seg_of[e] = self.nseg
                self.inH.add(e)
        self.marked.update(born)
        return born

    def recompute_rep(self):
        rep = {}
        for r in self.marked:
            todo = [r]; rep[r] = r
            for a in todo:
                nb = list(self.children[a])
                if self.par[a] is not None:
                    nb.append(self.par[a])
                for c in nb:
                    e = c if self.par.get(c) == a else a
                    if e in self.cut or c in rep:
                        continue
                    rep[c] = r; todo.append(c)
        assert len(rep) == len(self.tree_verts), "each component exactly one root"
        return rep

    def centroid(self, block):
        block = set(block)
        best = None
        for c in block:
            # sizes of components of block - c
            seen = {c}; ok = True
            nb = list(self.children[c]) + ([self.par[c]] if self.par[c] is not None else [])
            for s in nb:
                if s not in block or s in seen:
                    continue
                e = s if self.par.get(s) == c else c
                if e in self.cut:
                    continue
                todo = [s]; seen.add(s)
                for a in todo:
                    nb2 = list(self.children[a]) + ([self.par[a]] if self.par[a] is not None else [])
                    for z in nb2:
                        ee = z if self.par.get(z) == a else a
                        if z in block and z not in seen and ee not in self.cut:
                            seen.add(z); todo.append(z)
                if 2 * len(todo) > len(block):
                    ok = False; break
            if ok:
                best = c; break
        assert best is not None
        return best

    def request(self, x):
        """M126 request on a tree vertex. returns list of new roots."""
        if x in self.marked:
            return []
        old = self.rep
        a = old[x]
        comp = [v for v in self.tree_verts if old[v] == a]
        N = len(comp)
        born = self.atomic(x)
        rep = self.recompute_rep()
        for r in born:
            B = [v for v in comp if rep[v] == r]
            if 2 * len(B) > N:
                c = self.centroid(B)
                extra = self.atomic(c)
                rep2 = self.recompute_rep()
                # second op only changes B
                for v in self.tree_verts:
                    if rep2[v] != rep[v]:
                        assert v in set(B)
                born = born + extra
                rep = rep2
                break
        assert len(born) <= 4
        for r in born:
            assert old[r] == a, "new roots inside the requested point's old component"
        for v in self.tree_verts:
            if rep[v] != old[v]:
                assert old[v] == a and rep[v] in born
                self.nchanges[v] += 1
        self.rep = rep
        return born

    def root_of(self, v):
        return self.rep[v] if v in self.tv else v

    def roots(self):
        return set(self.marked) | self.extra

    def retained(self):
        return [e for e in self.tree_verts if e != self.root and e not in self.cut]

    # ---- brute force objects -------------------------------------------------
    def rootless_side(self, e):
        """component of (forest - e) not containing a marked vertex (brute force)."""
        sides = []
        for start in (e, self.par[e]):
            seen = {start}; todo = [start]
            for a in todo:
                nb = list(self.children[a]) + ([self.par[a]] if self.par[a] is not None else [])
                for c in nb:
                    ee = c if self.par.get(c) == a else a
                    if ee == e or ee in self.cut or c in seen:
                        continue
                    seen.add(c); todo.append(c)
            sides.append(seen)
        k = [len(s & self.marked) for s in sides]
        assert sorted(k) == [0, 1], k
        return sides[0] if k[0] == 0 else sides[1]

    def formula_side(self, e):
        """(set, sigma, f)"""
        if e in self.seg_of:
            edges, f = self.segs[self.seg_of[e]]
            Te = {v for v in self.tree_verts if self.insub(v, e)}
            Tf = {v for v in self.tree_verts if self.insub(v, f)}
            sigma = -1 if edges.index(e) < edges.index(f) else 1
            return Te ^ Tf, sigma, f
        return {v for v in self.tree_verts if self.insub(v, e)}, 1, None

    def check_structure(self):
        # LCA closure
        def lca(a, b):
            while a != b:
                if self.depth[a] < self.depth[b]:
                    a, b = b, a
                a = self.par[a]
            return a
        M = list(self.marked)
        for i in range(len(M)):
            for j in range(i):
                assert lca(M[i], M[j]) in self.marked, "LCA closure"
        # each virtual tree path: cut edge = lexicographic min
        cuts = set()
        for x in self.marked:
            if x == self.root:
                continue
            path = [x]
            while self.par[path[-1]] not in self.marked:
                path.append(self.par[path[-1]])
            f = min(path, key=self.key)
            cuts.add(f)
            assert [c for c in path if c in self.cut] == [f], "one cut per virtual path, the minimum"
        assert cuts == self.cut


class Chain:
    def __init__(self, n, m, depth, rng, noise=True, n_exc=2, forward_old=True):
        self.rng = rng; self.n = n; self.depth = depth
        self.noise = noise; self.n_exc = n_exc; self.forward_old = forward_old
        # connected multigraph: random tree + extra edges ; true weights even integers
        self.E = []
        for v in range(1, n):
            self.E.append([rng.randrange(v), v, 2 * rng.choice([1, 1, 2, 4, 8, 16])])
        for _ in range(m - (n - 1)):
            a, b = rng.randrange(n), rng.randrange(n)
            self.E.append([a, b, 2 * rng.choice([1, 1, 2, 4, 8, 16])])
        self.g = [0] * n
        for _ in range(n):
            a, b = rng.randrange(n), rng.randrange(n)
            d = rng.randrange(-5, 6)
            self.g[a] += d; self.g[b] -= d
        self.levels = []
        self.install_from(0)
        self.maxA = 0

    # p_i : top vertex -> level-i vertex (i = 0 is identity)
    def images(self, upto):
        p = list(range(self.n))
        out = [list(p)]
        for L in self.levels[:upto]:
            p = [L.root_of(v) for v in p]
            out.append(list(p))
        return out

    def install_from(self, i):
        self.levels = self.levels[:i]
        for j in range(i, self.depth):
            p = self.images(j)[j]
            verts = sorted(set(p))
            if len(verts) < 2:
                break
            ded = []
            for a, b, w in self.E:
                c = self.rng.choice([2, 3, 4]) if self.noise else 2   # D = (1, 1.5, 2) * G edge-wise
                ded.append((p[a], p[b], w * c // 2))
            grad = defaultdict(int)
            for v in range(self.n):
                grad[p[v]] += self.g[v]
            self.levels.append(Level(verts, ded, grad, self.rng, self.n_exc))

    def batch(self, k):
        """k random original edges change weight; gradient changes at both endpoints."""
        R = set()
        for _ in range(k):
            e = self.rng.randrange(len(self.E))
            a, b, w = self.E[e]
            self.E[e][2] = 2 * self.rng.choice([1, 2, 4, 8, 16, 32, 64])
            d = self.rng.randrange(-4, 5)
            self.g[a] += d; self.g[b] -= d
            R.update((a, b))
        T = len(R)
        A_sizes = []; F_sizes = []
        for i, L in enumerate(self.levels):
            old_known = L.tv | L.extra
            Aold = [x for x in R if x in old_known]       # points that existed at this level before the batch
            Fnew = [x for x in R if x not in old_known]   # brand-new points of this level
            assert len(Aold) <= T, (len(Aold), T)
            assert len(Fnew) <= 4 * i * T, (len(Fnew), i, T)
            self.maxratio = max(getattr(self, 'maxratio', 0), (len(Aold) + len(Fnew)) / ((1 + 4 * i) * T))
            A = [x for x in R if x in L.tv]
            F = [x for x in R if x not in L.tv]
            rold = {x: L.root_of(x) for x in R}          # old images, identity on non-tree points
            D = set()
            for x in F:
                if x not in L.extra:
                    L.extra.add(x); D.add(x)
            for x in A:
                rb = dict(L.rep)
                born = L.request(x)
                for d in born:
                    rold[d] = rb[d] if d not in rold else rold[d]
                D.update(born)
            # rold for D must be pre-batch root: recompute using pre-batch map stored
            if self.forward_old:
                Rn = set(D)
                for x in list(D) + list(R):
                    Rn.add(self.prebatch_root[i][x] if x in self.prebatch_root[i] else x)
            else:
                Rn = set(D) | {x for x in R if x in L.roots()}
            R = Rn
        return T

    def snapshot_prebatch(self):
        self.prebatch_root = []
        for L in self.levels:
            self.prebatch_root.append(dict(L.rep))

    # ------------------------------------------------------------------ checks
    def check(self, stats):
        imgs = self.images(len(self.levels))
        n = self.n
        union_edges = []
        for i, L in enumerate(self.levels):
            p = imgs[i]
            L.check_structure()
            assert set(p) == (L.tv | L.extra), "level vertex set = roots of previous level"
            gi = defaultdict(int)
            for v in range(n):
                gi[p[v]] += self.g[v]
            pre = defaultdict(set)
            for v in range(n):
                pre[p[v]].add(v)
            lim = 2 * int(math.floor(math.log2(len(L.tree_verts)))) + 1
            for v in L.tree_verts:
                assert L.nchanges[v] <= lim, (L.nchanges[v], lim)
                stats['maxchg'] = max(stats['maxchg'], L.nchanges[v])
            ret = L.retained()
            assert set(ret) <= L.install_retained
            for e in ret:
                union_edges.append((e, L.par[e], i))
                X = L.rootless_side(e)
                Xf, sigma, f = L.formula_side(e)
                assert X == Xf, "S1"
                assert not (X & L.marked), "S2"
                width = sum(w for a, b, w in self.E if (p[a] in X) != (p[b] in X))
                uf = L.u[f] if f is not None else 0
                if f is not None:
                    assert L.u[f] <= L.u[e]
                stats['tests'] += 1
                if not (width <= L.u[e] + uf <= 2 * L.u[e]):
                    stats['S3_fail'] += 1
                    if stats['S3_fail'] <= 3:
                        print('  S3 violation level', i, 'edge', e, 'width', width, 'u_e', L.u[e], 'u_f', uf)
                gX = sum(gi[v] for v in X)
                bf = L.b[f] if f is not None else 0
                if gX != sigma * (L.b[e] - bf):
                    stats['S4_fail'] += 1
                    if stats['S4_fail'] <= 3:
                        print('  S4 violation level', i, 'edge', e, gX, sigma * (L.b[e] - bf))
                L._side = getattr(L, '_side', {})
            # no-op
        # S9 unified tree
        term = sorted(set(imgs[len(self.levels)]))
        center = term[0]
        star = [(t, center, -1) for t in term[1:]]
        alle = union_edges + star
        assert len(alle) == n - 1, (len(alle), n)
        adj = defaultdict(list)
        for k, (a, b, lv) in enumerate(alle):
            adj[a].append((b, k)); adj[b].append((a, k))
        def comp(start, banned):
            seen = {start}; todo = [start]
            for a in todo:
                for c, k in adj[a]:
                    if k != banned and c not in seen:
                        seen.add(c); todo.append(c)
            return seen
        assert len(comp(0, None)) == n, "spanning tree"
        # sample some edges for the lifted-side check and the single-edge-drift check
        idxs = list(range(len(union_edges)))
        self.rng.shuffle(idxs)
        for k in idxs[:12]:
            a, b, i = union_edges[k]
            L = self.levels[i]
            X = L.rootless_side(a)
            lift = {v for v in range(n) if imgs[i][v] in X}
            inside = a if a in X else b
            assert comp(inside, k) == lift, "S9 lifted side = tree component"
            crossing = [kk for kk, (c, d, lv) in enumerate(alle) if (c in lift) != (d in lift)]
            assert crossing == [k], "exactly one tree edge changes its endpoint difference"
        # terminal step: union of terminal preimages crosses only star edges
        Z = set(self.rng.sample(term, max(1, len(term) // 2)))
        lift = {v for v in range(n) if imgs[len(self.levels)][v] in Z}
        for (c, d, lv) in alle:
            if (c in lift) != (d in lift):
                assert lv == -1
        # S10 telescoping identity and X_{i+1} <= X_i + sum true-width * |dx|
        x = [self.rng.randrange(-50, 51) for _ in range(n)]
        lhs = sum(self.g[v] * x[v] for v in range(n))
        rhs = 0
        for i, L in enumerate(self.levels):
            p = imgs[i]
            gi = defaultdict(int)
            for v in range(n):
                gi[p[v]] += self.g[v]
            Xi = sum(w * abs(x[p[a]] - x[p[b]]) for a, b, w in self.E)
            q = imgs[i + 1]
            Xn = sum(w * abs(x[q[a]] - x[q[b]]) for a, b, w in self.E)
            charge = 0
            for e in L.retained():
                X = L.rootless_side(e)
                child, parent = (e, L.par[e]) if e in X else (L.par[e], e)
                rhs += sum(gi[v] for v in X) * (x[child] - x[parent])
                width = sum(w for a, b, w in self.E if (p[a] in X) != (p[b] in X))
                charge += width * abs(x[child] - x[parent])
            assert Xn <= Xi + charge, "X_{i+1} <= X_i + U_i (with true widths)"
        q = imgs[len(self.levels)]
        gl = defaultdict(int)
        for v in range(n):
            gl[q[v]] += self.g[v]
        rhs += sum(gl[t] * x[t] for t in gl)
        assert lhs == rhs, "telescoping identity"


def run(seed, forward_old=True, verbose=False):
    rng = random.Random(seed)
    n = rng.randrange(8, 40)
    m = n - 1 + rng.randrange(0, 2 * n)
    depth = rng.choice([1, 2, 3, 4])
    C = Chain(n, m, depth, rng, noise=rng.random() < 0.7, n_exc=rng.randrange(0, 4), forward_old=forward_old)
    stats = defaultdict(int)
    C.check(stats)
    for step in range(rng.randrange(3, 14)):
        C.snapshot_prebatch()
        C.batch(rng.randrange(1, 4))
        C.check(stats)
        if rng.random() < 0.15 and C.levels:
            C.install_from(rng.randrange(len(C.levels)))
            C.check(stats)
    return stats


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    mode = sys.argv[2] if len(sys.argv) > 2 else 'full'
    tot = defaultdict(int)
    for seed in range(N):
        st = run(seed, forward_old=(mode == 'full'))
        for k, v in st.items():
            if k == 'maxchg':
                tot[k] = max(tot[k], v)
            else:
                tot[k] += v
    print(mode, dict(tot))
