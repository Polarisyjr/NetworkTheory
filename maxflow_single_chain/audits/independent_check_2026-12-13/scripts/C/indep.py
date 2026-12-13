"""Independent re-implementation of the M113/M160 cone tree + M148 MWU, written from the
paper text (cones.md, ranked.md), with every lemma-level inequality asserted."""
import sys, random, math
from heapq import heappush, heappop
from fractions import Fraction as F
from collections import defaultdict, Counter

def params(n, edges):
    p = len(edges)
    lo = min(c for _, _, c in edges); hi = max(c for _, _, c in edges)
    assert hi % lo == 0
    D = 4 * (1 + (2 * n * (p + 1) * (hi // lo)).bit_length() - 1)   # 4(1+floor(log2 ..))
    b = 1 + (4 * p).bit_length() - 1
    H = 1 + (b.bit_length() - 1)
    return D, b, H, 8 * (6 + 32 * b * D) * D, 48 * D + 256 * D * H * (D + b - 1)

def flog(num, den):  # floor(log2(num/den)), num>=den>0
    assert num >= den > 0
    return (num // den).bit_length() - 1

class Viol(Exception): pass

def tree(n, edges, w, ranked, stats, Doverride=None):
    p = len(edges); W = sum(w)
    D, b, H, Pold, Pnew = params(n, edges)
    if Doverride: D = Doverride
    cmax = max(c for _, _, c in edges)
    h = [p * wi + W for wi in w]
    lam = [h[e] * (cmax // edges[e][2]) for e in range(p)]   # lambda * cmax
    hm = [h[e] * cmax for e in range(p)]                     # mass * cmax
    unit = W * cmax
    out = []          # tree edge ids
    sep_cost = [0]    # sum over first-separated edges of c_e * 4R  (scaled by cmax)
    tot_dist = [0]
    def node(V, ids, root, k, depth):
        if len(V) <= 1: return {root: 0}, 0   # tree-dist map, allowance used
        if k <= 0: raise Viol('depth exceeded D')
        stats['maxdepth'] = max(stats['maxdepth'], depth + 1)
        adj = {u: [] for u in V}; mass = dict.fromkeys(V, 0); M = 0
        for e in ids:
            a, c_, c = edges[e]
            adj[a].append((c_, e)); adj[c_].append((a, e))
            mass[a] += hm[e]; mass[c_] += hm[e]; M += hm[e]
        B = 2 * M
        # central Dijkstra
        dist = {root: 0}; par = {}; heap = [(0, root)]; order = []; done = set()
        while heap:
            t, u = heappop(heap)
            if u in done: continue
            done.add(u); order.append(u)
            for v, e in adj[u]:
                z = t + lam[e]
                if v not in dist or z < dist[v]:
                    dist[v] = z; par[v] = (u, e); heappush(heap, (z, v))
        if len(order) != len(V): raise Viol('node not connected')
        R = dist[order[-1]]; assert R > 0
        # central ball: thresholds R/3 and distinct distances in (R/3, R/2]
        cands = sorted({F(R, 3)} | {F(dist[v]) for v in V if F(R, 3) < dist[v] <= F(R, 2)})
        ball = None
        for r in cands:
            S = {v for v in V if dist[v] <= r}
            cut = sum(edges[e][2] for e in ids if (edges[e][0] in S) != (edges[e][1] in S))
            if R * cut <= 6 * M:
                ball = S; C0 = cut; rr = r; break
        if ball is None: raise Viol('no central radius')
        for v in ball:
            if v != root and par[v][0] not in ball: raise Viol('ball SP prefix broken')
        free = set(V) - ball
        parts = [(ball, root, None, 0, 0)]   # (set, root, bridge, g, v_i)
        rnk = flog(B, unit); 
        if not rnk <= b - 1: raise Viol('rank bound')
        cuts_paid = C0
        for x in order[1:]:
            if x not in free or par[x][0] not in ball: continue
            red = {x: 0}; heap = [(0, x)]; S = set(); C = 0; Vol = 0
            while True:
                while heap and heap[0][1] in S: heappop(heap)
                if not heap:
                    raise Viol('cone exhausted without stop')  # C==0 should have stopped
                t = heap[0][0]
                if 4 * D * t > R: raise Viol('cone radius exceeded R/(4D): t=%s R=%s' % (t, R))
                while heap and heap[0][0] == t:
                    _, u = heappop(heap)
                    if u in S: continue
                    S.add(u); Vol += mass[u]
                    for v, e in adj[u]:
                        if v not in free: continue
                        c = edges[e][2]
                        C += -c if v in S else c
                        z = t + lam[e] + dist[u] - dist[v]
                        if z < t: raise Viol('negative reduced length')
                        if z > t + 2 * lam[e]: raise Viol('reduced length > 2 lambda')
                        if v not in red or z < red[v]:
                            red[v] = z; heappush(heap, (z, v))
                if not (unit <= Vol <= B): raise Viol('V range')
                if ranked:
                    l = flog(Vol, unit); a = rnk - l + 1; g = 1 << (a.bit_length() - 1)
                    ok = R * C <= 16 * D * H * g * Vol
                else:
                    g = b; ok = R * C <= 16 * D * b * Vol
                if ok: break
                stats['grow'] += 1
            stats['cone_t_over_alphaR'] = max(stats['cone_t_over_alphaR'], F(4 * D * t, R))
            # invariant: remaining vertices keep SP-tree ancestors
            free -= S
            for v in free:
                if par[v][0] in S: raise Viol('remaining vertex lost its SP parent to a cone')
            # reduced path bound: induced radius from x
            parts.append((S, x, par[x][1], g, Vol)); cuts_paid += C
        if free: raise Viol('not covered')
        lab = {v: i for i, (S, *_r) in enumerate(parts) for v in S}
        rows = [[] for _ in parts]; cut = 0; crossing = []
        for e in ids:
            a, c_, c = edges[e]
            if lab[a] == lab[c_]: rows[lab[a]].append(e)
            else: cut += c; crossing.append(e)
        if cut != cuts_paid: raise Viol('cut accounting mismatch %d %d' % (cut, cuts_paid))
        gv = sum(g * v for (_, _, _, g, v) in parts)
        if ranked:
            if not R * cut <= 6 * M + 16 * D * H * gv: raise Viol('node cut bound')
        else:
            if not R * cut <= (6 + 32 * b * D) * M: raise Viol('node cut bound old')
        if sum(v for *_x, v in parts[1:]) + sum(mass[v] for v in ball) != B: raise Viol('sum v_i')
        # recurse
        td = {}
        for i, (S, x, br, g, vi) in enumerate(parts):
            sub = node(S, rows[i], x, k - 1, depth + 1)[0]
            ui = 2 * sum(hm[e] for e in rows[i])
            if ranked and len(S) > 1:
                si = flog(ui, unit)
                if not g + si <= rnk + 1: raise Viol('g_i+s_i<=r+1')
            if i == 0:
                for y, d in sub.items(): td[y] = d
            else:
                out.append(br)
                a_ = par[x][0]
                assert lam[br] == dist[x] - dist[a_]
                base = td[a_] + lam[br]
                for y, d in sub.items(): td[y] = base + d
        for y in V:   # (4): dist_T(o,y) <= delta(y) + (k/D) R
            if not (dist[y] <= td[y] and D * (td[y] - dist[y]) <= k * R):
                raise Viol('pointwise (4) fails')
        for e in crossing:
            a, c_, c = edges[e]
            if td[a] + td[c_] > 4 * R: raise Viol('4R')
            sep_cost[0] += c * 4 * R
            tot_dist[0] += c * (td[a] + td[c_])
        return td, 0
    node(list(range(n)), list(range(p)), 0, D, 0)
    if len(out) != n - 1: raise Viol('not a spanning tree')
    P = Pnew if ranked else Pold
    if not sep_cost[0] <= P * p * unit: raise Viol('row bound via separated cost')
    return out, (D, b, H, P)

def fund_cuts(n, edges, T):
    """brute force: for every edge walk its tree path."""
    adj = [[] for _ in range(n)]
    for e in T:
        a, b, _ = edges[e]; adj[a].append((b, e)); adj[b].append((a, e))
    par = [None] * n; par[0] = (0, -1); order = [0]; depth = [0] * n
    for u in order:
        for v, e in adj[u]:
            if par[v] is None: par[v] = (u, e); depth[v] = depth[u] + 1; order.append(v)
    assert len(order) == n
    load = Counter()
    for a, b, c in edges:
        while a != b:
            if depth[a] < depth[b]: a, b = b, a
            load[par[a][1]] += c; a = par[a][0]
    return load

def family(n, edges, j, ranked, stats, A=None, rng=None, xs=()):
    """MWU family. A=None -> proven coefficient; otherwise use A as claimed row coefficient
    (and verify the row bound each round; raise KeyError-like if the row bound itself fails)."""
    p = len(edges)
    D, b, H, Pold, Pnew = params(n, edges)
    Aproved = Pnew if ranked else Pold
    if A is None: A = Aproved
    T = -(-A * p // j)
    k = 1
    need = F(T * ((2 * p - 1).bit_length()), A)       # T*ceil(log2(2p))/A
    while k < need: k *= 2
    assert T * math.log(p) <= k * A + 1e-9
    w = [T] * p; W0 = sum(w)
    zsum = [F(0)] * p
    bills = []   # per round: dict edge-> 2u (retained)
    maxrow = F(0)
    for rnd in range(k):
        W = sum(w)
        Tr, _ = tree(n, edges, w, ranked, stats)
        u = fund_cuts(n, edges, Tr)
        row = sum(F((p * w[e] + W) * u[e], edges[e][2]) for e in Tr) / (p * W)
        maxrow = max(maxrow, row)
        if row > Aproved: raise Viol('row bound (1) violated: %s > %s' % (float(row), Aproved))
        if row > A: return ('rowfail', float(row))
        exc = [e for e in Tr if u[e] > T * edges[e][2]]
        if len(exc) > j: raise Viol('too many exceptions %d > %d' % (len(exc), j))
        bill = {}
        Wn = W
        for e in Tr:
            if e in exc: continue
            c = edges[e][2]; z = F(u[e], c); zsum[e] += z
            inc = -(-(w[e] * u[e]) // (T * c)); w[e] += inc
            bill[e] = 2 * u[e]
        if not (sum(w) - W) * T <= (A + 1) * W: raise Viol('W growth')
        bills.append(bill)
    if max(zsum) > k * (4 * A + 2): raise Viol('column mean > 4A+2: %s' % float(max(zsum) / k))
    # polynomial growth
    if not sum(w) <= W0 * math.exp(k * (A + 1) / T) * (1 + 1e-9): raise Viol('total growth')
    stats['max_w_growth_log_p'] = max(stats['max_w_growth_log_p'], math.log(sum(w) / W0) / math.log(max(p, 2)))
    # expectation inequality for fixed x
    for x in xs:
        tv = sum(c * abs(x[a] - x[b_]) for a, b_, c in edges)
        ex = F(sum(sum(pr * abs(x[edges[e][0]] - x[edges[e][1]]) for e, pr in bill.items()) for bill in bills), k)
        if ex > (8 * A + 4) * tv: raise Viol('expectation inequality')
        if tv: stats['max_E_over_TV'] = max(stats['max_E_over_TV'], float(ex / tv))
    stats['maxrow'] = max(stats['maxrow'], float(maxrow))
    stats['max_mean_z'] = max(stats['max_mean_z'], float(max(zsum) / k))
    stats['rounds'] += k; stats['families'] += 1
    return ('ok', float(maxrow), float(max(zsum) / k), k)
