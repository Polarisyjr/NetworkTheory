"""routeA_claude lab core: instances, exact LPs, randomized low-stretch spanning trees,
tree arithmetic, a one-level VT-BRT oracle and the l1-IPM potential.

Conventions
- Edge e = (tail, head); a flow/circulation x is a vector on edges, B x = 0 means circulation,
  with B[head, e] = +1 and B[tail, e] = -1.
- Unit capacities, 0 < f < 1.  Potential of CKLPGS22 type:
    Phi(f) = 20 m log(c.f - F*) + sum (1-f)^-a + f^-a ,   a = 1 / (4 ln m)
  gradient g, lengths ell = (1-f)^(-1-a) + f^(-1-a)  (ell_e >= 1/slack_e).
- Ratio of a circulation x:  g.x / ||ell * x||_1  (we look for the most negative one).
"""
import heapq
import math

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog


# ----------------------------------------------------------------------------- instances
def make_instance(kind, size, seed):
    rng = np.random.default_rng(seed)
    if kind == "grid":
        k = size
        n = k * k
        E = []
        for r in range(k):
            for q in range(k):
                u = r * k + q
                if q + 1 < k:
                    E.append((u, u + 1))
                if r + 1 < k:
                    E.append((u, u + k))
    elif kind == "reg4":
        import networkx as nx
        n = size
        G = nx.random_regular_graph(4, n, seed=int(seed))
        E = list(G.edges())
    elif kind.startswith("bell"):
        # dumbbell: two random 4-regular graphs on `size` vertices each, joined by k random edges
        # kind = "bell<k>", e.g. "bell40"
        import networkx as nx
        k = int(kind[4:])
        N = size
        A = nx.random_regular_graph(4, N, seed=int(seed))
        Bg = nx.random_regular_graph(4, N, seed=int(seed) + 1000)
        E = list(A.edges()) + [(u + N, v + N) for u, v in Bg.edges()]
        E += [(int(rng.integers(N)), int(N + rng.integers(N))) for _ in range(k)]
        n = 2 * N
    else:
        raise ValueError(kind)
    E = np.array(E, dtype=np.int64)
    flip = rng.random(len(E)) < 0.5            # random orientations
    E[flip] = E[flip][:, ::-1]
    c = rng.integers(-10, 11, size=len(E)).astype(float)
    f0 = np.full(len(E), 0.5)
    return n, E, c, f0


def incidence(n, E):
    m = len(E)
    rows = np.concatenate([E[:, 1], E[:, 0]])
    cols = np.concatenate([np.arange(m), np.arange(m)])
    vals = np.concatenate([np.ones(m), -np.ones(m)])
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, m))


def optimal_flow(n, E, c, f0):
    B = incidence(n, E)
    res = linprog(c, A_eq=B, b_eq=B @ f0, bounds=(0, 1), method="highs")
    assert res.status == 0, res.message
    return res.x


def min_ratio_lp(n, E, g, ell, B=None):
    """Exact min over circulations x != 0 of g.x / ||ell x||_1 (<= 0).
    Returns (value, x normalised to ||ell x||_1 = 1)."""
    m = len(E)
    if B is None:
        B = incidence(n, E)
    A = sp.hstack([B, -B]).tocsr()
    norm_row = sp.csr_matrix(np.concatenate([ell, ell])[None, :])
    A_eq = sp.vstack([A, norm_row]).tocsr()
    b_eq = np.zeros(n + 1)
    b_eq[-1] = 1.0
    res = linprog(np.concatenate([g, -g]), A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if res.status != 0:
        return 0.0, np.zeros(m)
    x = res.x[:m] - res.x[m:]
    return float(res.fun), x


# ----------------------------------------------------------------------------- LSST
def random_lsst(n, E, ell, rng):
    """Bottom-up randomized low-stretch spanning tree (AKPW-style scales, MPX exponential-shift
    clustering at each scale).  Returns the list of tree edge ids (n-1 of them)."""
    m = len(E)
    parent = np.arange(n)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    tree = []
    scale = float(ell.min()) * 2.0
    order = np.argsort(ell)
    while len(tree) < n - 1:
        comp = np.array([find(v) for v in range(n)])
        ids = order[ell[order] <= scale]
        cu, cv = comp[E[ids, 0]], comp[E[ids, 1]]
        keep = cu != cv
        ids, cu, cv = ids[keep], cu[keep], cv[keep]
        if len(ids) == 0:
            scale *= 2.0
            continue
        nodes = np.unique(np.concatenate([cu, cv]))
        adj = {int(x): [] for x in nodes}
        for e, a, b in zip(ids, cu, cv):
            adj[int(a)].append((int(b), int(e)))
            adj[int(b)].append((int(a), int(e)))
        beta = 2.0 * math.log(len(nodes) + 1.0) / scale
        shift = {x: rng.exponential(1.0 / beta) for x in adj}
        top = max(shift.values())
        dist = {x: top - shift[x] for x in adj}
        pred = {x: -1 for x in adj}
        pq = [(dist[x], x) for x in adj]
        heapq.heapify(pq)
        done = set()
        while pq:
            d, x = heapq.heappop(pq)
            if x in done:
                continue
            done.add(x)
            for y, e in adj[x]:
                nd = d + ell[e]
                if y not in done and nd < dist[y]:
                    dist[y] = nd
                    pred[y] = e
                    heapq.heappush(pq, (nd, y))
        for x, e in pred.items():
            if e >= 0:
                a, b = find(E[e, 0]), find(E[e, 1])
                if a != b:
                    parent[a] = b
                    tree.append(int(e))
        scale *= 2.0
    return tree


# ----------------------------------------------------------------------------- tree arithmetic
class Tree:
    def __init__(self, n, E, tree_ids, root=0):
        self.n, self.E = n, E
        m = len(E)
        self.in_tree = np.zeros(m, dtype=bool)
        self.in_tree[tree_ids] = True
        adj = [[] for _ in range(n)]
        for e in tree_ids:
            a, b = E[e]
            adj[a].append((b, e, +1))      # parent a -> child b along orientation: +1
            adj[b].append((a, e, -1))
        self.parent = np.full(n, -1)
        self.pedge = np.full(n, -1)
        self.psign = np.zeros(n)
        self.hop = np.zeros(n, dtype=np.int64)
        layers, seen, frontier = [np.array([root])], np.zeros(n, bool), [root]
        seen[root] = True
        while frontier:
            nxt = []
            for x in frontier:
                for y, e, s in adj[x]:
                    if not seen[y]:
                        seen[y] = True
                        self.parent[y], self.pedge[y], self.psign[y] = x, e, s
                        self.hop[y] = self.hop[x] + 1
                        nxt.append(y)
            if nxt:
                layers.append(np.array(nxt))
            frontier = nxt
        assert seen.all(), "tree does not span"
        self.layers = layers
        self.order = np.concatenate(layers)
        LOG = max(1, int(self.hop.max()).bit_length())
        up = [np.where(self.parent < 0, np.arange(n), self.parent)]
        for _ in range(LOG):
            up.append(up[-1][up[-1]])
        self.up = up
        self.lca_e = self.lca(E[:, 0], E[:, 1])

    def lca(self, u, v):
        u, v = u.copy(), v.copy()
        h = self.hop
        swap = h[u] < h[v]
        u[swap], v[swap] = v[swap], u[swap]
        diff = h[u] - h[v]
        for k in range(len(self.up)):
            sel = (diff >> k) & 1 == 1
            u[sel] = self.up[k][u[sel]]
        for k in range(len(self.up) - 1, -1, -1):
            a, b = self.up[k][u], self.up[k][v]
            sel = a != b
            u[sel], v[sel] = a[sel], b[sel]
        out = np.where(u == v, u, self.up[0][u])
        return out

    def potentials(self, ell, g):
        D = np.zeros(self.n)
        phi = np.zeros(self.n)
        for L in self.layers[1:]:
            p, e = self.parent[L], self.pedge[L]
            D[L] = D[p] + ell[e]
            phi[L] = phi[p] + self.psign[L] * g[e]
        return D, phi

    def fundamental(self, ell, g):
        """gain and length of every fundamental cycle C(e) = e (tail->head) + tree path head->tail.
        For tree edges gain = 0, length = 2 ell (never selected)."""
        D, phi = self.potentials(ell, g)
        u, v, l = self.E[:, 0], self.E[:, 1], self.lca_e
        dT = D[u] + D[v] - 2 * D[l]
        gain = g + phi[u] - phi[v]
        gain[self.in_tree] = 0.0
        return gain, ell + dT, dT, D, phi

    def path_vec(self, x, y, coef, out):
        """add coef * (oriented parent->child path from ancestor y down to x) into out."""
        while x != y:
            out[self.pedge[x]] += coef * self.psign[x]
            x = self.parent[x]

    def cycle_vec(self, e):
        m = len(self.E)
        out = np.zeros(m)
        u, v, l = self.E[e, 0], self.E[e, 1], self.lca_e[e]
        out[e] = 1.0
        self.path_vec(v, l, -1.0, out)    # v up to lca: child->parent traversal
        self.path_vec(u, l, +1.0, out)    # lca down to u
        return out

    def loads(self, w):
        """per tree edge (indexed by child vertex) total |w| of off-tree edges whose path uses it."""
        acc = np.zeros(self.n)
        off = ~self.in_tree
        np.add.at(acc, self.E[off, 0], w[off])
        np.add.at(acc, self.E[off, 1], w[off])
        np.add.at(acc, self.lca_e[off], -2 * w[off])
        for L in reversed(self.layers[1:]):
            np.add.at(acc, self.parent[L], acc[L])
        return acc


# ----------------------------------------------------------------------------- one-level VT-BRT
def vtbrt_level1(tree, buffer_ids, ell, g, D, phi):
    """Exact min-ratio on G_B = compressed Steiner tree of V(B) + B (01, Thm 2.1).
    Returns (ratio, lifted circulation on G normalised to ||ell x||_1 = 1, |E(G_B)|)."""
    E = tree.E
    m = len(E)
    if len(buffer_ids) == 0:
        return 0.0, np.zeros(m), 0
    n = tree.n
    term = np.zeros(n, bool)
    term[E[buffer_ids, 0]] = True
    term[E[buffer_ids, 1]] = True
    cnt = term.astype(np.int64)
    for L in reversed(tree.layers[1:]):
        np.add.at(cnt, tree.parent[L], cnt[L])
    total = int(term.sum())
    steiner_child = (cnt > 0) & (cnt < total) & (tree.parent >= 0)   # edge (x, parent x) in Steiner tree
    sdeg = steiner_child.astype(np.int64)
    np.add.at(sdeg, tree.parent[steiner_child], 1)
    on = steiner_child.copy()
    on[tree.parent[steiner_child]] = True
    on |= term
    top_cands = np.where(on & ~steiner_child)[0]
    virt = term | (on & (sdeg >= 3)) | np.isin(np.arange(n), top_cands)
    vid = -np.ones(n, dtype=np.int64)
    vlist = np.where(virt)[0]
    vid[vlist] = np.arange(len(vlist))
    arcs = []   # (a, b, gain a->b, length, kind, payload)
    for x in vlist:
        if not steiner_child[x]:
            continue
        y = tree.parent[x]
        while not virt[y]:
            y = tree.parent[y]
        arcs.append((vid[y], vid[x], phi[x] - phi[y], D[x] - D[y], 0, (x, y)))
    for e in buffer_ids:
        arcs.append((vid[E[e, 0]], vid[E[e, 1]], g[e], ell[e], 1, e))
    k = len(arcs)
    nv = len(vlist)
    rows, cols, vals = [], [], []
    for j, (a, b, _, _, _, _) in enumerate(arcs):
        rows += [b, a, a, b]
        cols += [j, j, k + j, k + j]
        vals += [1.0, -1.0, 1.0, -1.0]
    A = sp.csr_matrix((vals, (rows, cols)), shape=(nv, 2 * k))
    gain = np.array([a[2] for a in arcs])
    length = np.array([a[3] for a in arcs])
    A_eq = sp.vstack([A, sp.csr_matrix(np.concatenate([length, length])[None, :])]).tocsr()
    b_eq = np.zeros(nv + 1)
    b_eq[-1] = 1.0
    res = linprog(np.concatenate([gain, -gain]), A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if res.status != 0:
        return 0.0, np.zeros(m), k
    y = res.x[:k] - res.x[k:]
    out = np.zeros(m)
    for j, (a, b, _, _, kind, pay) in enumerate(arcs):
        if abs(y[j]) < 1e-15:
            continue
        if kind == 1:
            out[pay] += y[j]
        else:
            x, top = pay
            tree.path_vec(x, top, y[j], out)
    return float(res.fun), out, k


def forest_components(tree, cut_child):
    """cut_child[x] = True removes tree edge (x, parent x).  Returns component id per vertex."""
    comp = np.arange(tree.n)
    comp[tree.order[0]] = tree.order[0]
    for L in tree.layers[1:]:
        keep = ~cut_child[L]
        comp[L[keep]] = comp[tree.parent[L[keep]]]
    return comp


def vtbrt_forest(tree, cut_child, buffer_ids, ell, g, D, phi):
    """Exact min ratio on G_B for the forest F = T minus cut edges (Thm 2.1 with a forest):
    buffer_ids must contain every off-forest edge whose endpoints lie in different components
    and every cut tree edge.  Steiner compression is done per component."""
    E = tree.E
    m = len(E)
    if len(buffer_ids) == 0:
        return 0.0, np.zeros(m), 0
    n = tree.n
    term = np.zeros(n, bool)
    term[E[buffer_ids, 0]] = True
    term[E[buffer_ids, 1]] = True
    comp = forest_components(tree, cut_child)
    tot = np.bincount(comp, weights=term.astype(float), minlength=n)
    cnt = term.astype(np.int64)
    for L in reversed(tree.layers[1:]):
        keep = L[~cut_child[L]]
        np.add.at(cnt, tree.parent[keep], cnt[keep])
    has_par = (tree.parent >= 0) & ~cut_child
    steiner_child = has_par & (cnt > 0) & (cnt < tot[comp])
    sdeg = steiner_child.astype(np.int64)
    np.add.at(sdeg, tree.parent[steiner_child], 1)
    on = steiner_child.copy()
    on[tree.parent[steiner_child]] = True
    on |= term
    tops = on & ~steiner_child
    virt = term | (on & (sdeg >= 3)) | tops
    vid = -np.ones(n, dtype=np.int64)
    vlist = np.where(virt)[0]
    vid[vlist] = np.arange(len(vlist))
    arcs = []
    for x in vlist:
        if not steiner_child[x]:
            continue
        y = tree.parent[x]
        while not virt[y]:
            y = tree.parent[y]
        arcs.append((vid[y], vid[x], phi[x] - phi[y], D[x] - D[y], 0, (x, y)))
    for e in buffer_ids:
        arcs.append((vid[E[e, 0]], vid[E[e, 1]], g[e], ell[e], 1, e))
    k, nv = len(arcs), len(vlist)
    rows, cols, vals = [], [], []
    for j, (a, b, _, _, _, _) in enumerate(arcs):
        rows += [b, a, a, b]
        cols += [j, j, k + j, k + j]
        vals += [1.0, -1.0, 1.0, -1.0]
    A = sp.csr_matrix((vals, (rows, cols)), shape=(nv, 2 * k))
    gain = np.array([a[2] for a in arcs])
    length = np.array([a[3] for a in arcs])
    A_eq = sp.vstack([A, sp.csr_matrix(np.concatenate([length, length])[None, :])]).tocsr()
    b_eq = np.zeros(nv + 1)
    b_eq[-1] = 1.0
    res = linprog(np.concatenate([gain, -gain]), A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if res.status != 0:
        return 0.0, np.zeros(m), k
    y = res.x[:k] - res.x[k:]
    out = np.zeros(m)
    for j, (a, b, _, _, kind, pay) in enumerate(arcs):
        if abs(y[j]) < 1e-15:
            continue
        if kind == 1:
            out[pay] += y[j]
        else:
            x, top = pay
            tree.path_vec(x, top, y[j], out)
    return float(res.fun), out, k


# ----------------------------------------------------------------------------- IPM potential
class Potential:
    def __init__(self, c, Fstar, m):
        self.c, self.Fstar, self.m = c, Fstar, m
        self.a = 1.0 / (4.0 * math.log(m))

    def gap(self, f):
        return float(self.c @ f) - self.Fstar

    def value(self, f):
        a = self.a
        if np.any(f <= 0) or np.any(f >= 1):
            return math.inf
        gp = self.gap(f)
        if gp <= 0:
            return -math.inf
        return 20 * self.m * math.log(gp) + float(np.sum((1 - f) ** -a + f ** -a))

    def grad_len(self, f):
        a = self.a
        sp_, sm_ = 1 - f, f
        ell = sp_ ** (-1 - a) + sm_ ** (-1 - a)
        g = (20 * self.m / self.gap(f)) * self.c + a * (sp_ ** (-1 - a) - sm_ ** (-1 - a))
        return g, ell

    def step(self, f, x, eta0=0.1):
        """x circulation with g.x < 0 and ||ell x||_1 = 1  =>  |x_e| <= slack_e."""
        cur = self.value(f)
        eta = eta0
        while eta > 1e-10:
            fn = f + eta * x
            if np.all(fn > 0) and np.all(fn < 1) and self.value(fn) < cur:
                return fn, eta
            eta *= 0.5
        return f, 0.0
