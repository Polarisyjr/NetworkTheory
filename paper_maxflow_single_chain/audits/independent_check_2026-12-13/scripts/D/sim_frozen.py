"""Independent sanity simulation of the frozen-sample eviction rule (M136/M165).
Multigraph on n vertices given by pair multiplicities; parallel edges are exchangeable,
so we track counts only.  Pruner = brute-force 'ideal' pruner enforcing the stable
expansion F(dX) >= gamma*Delta*|X| (not the heights pruner; volume bound only measured).
Adversary sees the sample and tries to force error evictions cheaply.
"""
import sys, math, itertools
import numpy as np

def run(n, Mbase, phi, eps, rate_scale, seed, strategy, verbose=False):
    rng = np.random.default_rng(seed)
    # multiplicities
    M = np.zeros((n, n), dtype=np.int64)
    for u in range(n):
        for v in range(u+1, n):
            M[u, v] = M[v, u] = int(Mbase * (0.5 + 0.5*rng.random()))
    Delta = int(M.sum(1).max())
    b = math.ceil(4/phi); gamma = 3*phi/4
    delta = 2.0**math.floor(math.log2(eps*gamma/4))
    N = max(16, int(M.sum()//2), Delta); h = math.ceil(math.log2(2*N))
    praw = 65536*h*b/(delta**2*Delta) * rate_scale
    p = min(1.0, 2.0**math.ceil(math.log2(praw)))
    if p >= 1: return None
    # check initial expansion 2*phi*Delta*k
    subs = np.array(list(itertools.product([0, 1], repeat=n)), dtype=np.float64)
    def cuts(W, Smask):
        Xs = subs * Smask
        return ((Xs @ W) * (Smask - Xs)).sum(1)
    full = np.ones(n)
    ks = subs.sum(1)
    c0 = cuts(M.astype(float), full)
    okexp = all(c0[i] >= 2*phi*Delta*min(ks[i], n-ks[i]) - 1e-6 for i in range(len(subs)))
    X = np.zeros((n, n), dtype=np.int64)
    for u in range(n):
        for v in range(u+1, n):
            X[u, v] = X[v, u] = rng.binomial(M[u, v], p)
    Y = X/p - M                      # y per pair (sample weight minus real), static
    # static interior bound for all X (consequence of good event)
    inter = ((subs @ Y) * subs).sum(1)/2
    interior_ok = bool(np.all(np.abs(inter) <= delta*Delta*ks + 1e-6))
    row0_ok = bool(np.all(np.abs(Y.sum(1)) <= delta*Delta/2))
    alive = np.ones(n, dtype=bool)
    F = M.copy()                     # live real edges inside block
    a = np.zeros(n, dtype=np.int64)  # external deletion counters
    order = []; reason = {}
    stats = dict(D=0, internal=0, exits=0, maxrel=0.0, maxabs_ratio=0.0, viol=0)
    def z():
        Sm = alive.astype(float)
        return (Y * Sm[None, :]).sum(1)
    def evict(vs):
        for v in vs:
            if alive[v]:
                alive[v] = False; order.append(v)
                stats['exits'] += int(F[v].sum()); F[v, :] = 0; F[:, v] = 0
    def prune():
        # ideal pruner: remove sets violating stable expansion
        while True:
            Sm = alive.astype(float); s = int(Sm.sum())
            if s == 0: return
            if s == 1:
                evict(list(np.flatnonzero(alive))); return
            c = cuts(F.astype(float), Sm); k = (subs*Sm).sum(1)
            cand = [(c[i]/k[i], i) for i in range(len(subs))
                    if 0 < k[i] <= s/2 and np.all(subs[i] <= Sm) and c[i] < gamma*Delta*k[i]]
            if not cand: return
            _, i = min(cand)
            evict(list(np.flatnonzero(subs[i] > 0)))
    def stabilise():
        prune()
        while True:
            zz = z()
            bud = [v for v in range(n) if alive[v] and a[v] > delta*Delta]
            err = [v for v in range(n) if alive[v] and abs(zz[v]) > delta*Delta]
            if bud: v = bud[0]; why = 'budget'
            elif err: v = err[0]; why = 'error'
            else: break
            reason[v] = why
            pos = len(order)
            stats['internal'] += int(F[v].sum())
            # internal deletions of v's row: these edges exit; then v is pruned first in its group
            F[v, :] = 0; F[:, v] = 0
            alive[v] = False; order.append(v)
            prune()
        check()
    def check():
        Sm = alive.astype(float); s = int(Sm.sum())
        if s < 2: return
        Hc = cuts((X/p), Sm); Fc = cuts(F.astype(float), Sm); k = (subs*Sm).sum(1)
        for i in range(len(subs)):
            if 0 < k[i] <= s/2 and np.all(subs[i] <= Sm):
                err = abs(Hc[i]-Fc[i])
                stats['maxabs_ratio'] = max(stats['maxabs_ratio'], err/(4*delta*Delta*k[i]))
                stats['maxrel'] = max(stats['maxrel'], err/Fc[i])
                if interior_ok and err > 4*delta*Delta*k[i] + 1e-3: stats['viol'] += 1
    def delete(u, v, cnt):
        cnt = int(min(cnt, F[u, v]))
        if cnt <= 0 or not (alive[u] and alive[v]): return 0
        F[u, v] -= cnt; F[v, u] -= cnt; a[u] += cnt; a[v] += cnt; stats['D'] += cnt
        stabilise(); return cnt
    step = int(delta*Delta/4) + 1
    for it in range(400):
        live = list(np.flatnonzero(alive))
        if len(live) < 3: break
        if strategy == 'random':
            u, v = rng.choice(live, 2, replace=False); delete(u, v, step)
        else:
            # targeted: pick target t and neighbours u whose pair has the most negative y(t,u)
            zz = z()
            t = max(live, key=lambda v: abs(zz[v]))
            sgn = 1 if zz[t] >= 0 else -1
            others = [u for u in live if u != t]
            # removing u changes z_t by -Y[t,u]; want to increase |z_t|
            others.sort(key=lambda u: sgn*Y[t, u])
            u1, u2 = others[0], others[1]
            if delete(u1, u2, step) == 0:
                u, v = rng.choice(live, 2, replace=False); delete(u, v, step)
    # first-touch audit of error evictions
    prev = np.zeros(n, dtype=bool); ft_ok = True
    for v in order:
        if reason.get(v) == 'error':
            val = (Y[v] * (~prev)).sum()
            ft_ok &= abs(val) > delta*Delta
        prev[v] = True
    R = len(order); C = sum(1 for v in order if reason.get(v) == 'error')
    A = sum(1 for v in order if reason.get(v) == 'budget')
    return dict(p=p, pDelta=p*Delta, Delta=Delta, delta=delta, b=b, h=h, okexp=okexp, interior_ok=interior_ok,
                row0_ok=row0_ok, R=R, C=C, A=A, ok16b=(16*b*C <= R), ft_ok=ft_ok,
                dDR=delta*Delta*R, bD8=8*b*stats['D'], **stats)

if __name__ == '__main__':
    n = 10
    for strategy in ['random', 'targeted']:
        for ls in [0, -8, -12, -16, -20, -24]:
            agg = []
            for seed in range(6):
                r = run(n, 2**40, 1/8, 0.5, 2.0**ls, seed, strategy)
                if r: agg.append(r)
            if not agg: print(strategy, ls, 'p=1'); continue
            print(strategy, 'rate*2^%d' % ls, 'pDelta=%.3g' % agg[0]['pDelta'],
                  'okexp', all(r['okexp'] for r in agg),
                  'interior_ok', sum(r['interior_ok'] for r in agg), '/', len(agg),
                  'row0_ok', sum(r['row0_ok'] for r in agg),
                  'R', [r['R'] for r in agg], 'C', [r['C'] for r in agg], 'A', [r['A'] for r in agg],
                  'maxerr/(4dDk) %.3f' % max(r['maxabs_ratio'] for r in agg),
                  'maxrel %.3f' % max(r['maxrel'] for r in agg),
                  'viol', sum(r['viol'] for r in agg), 'ft_ok', all(r['ft_ok'] for r in agg),
                  'dDR<=8bD', all(r['dDR'] <= r['bD8'] for r in agg))
