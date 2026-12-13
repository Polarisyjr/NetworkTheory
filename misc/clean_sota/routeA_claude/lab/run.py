"""Does adaptivity (the IPM steering along the data structure's own cycles) break an oblivious
low-stretch-tree min-ratio-cycle oracle, and where?

Data structure (same in both modes): one-level VT-BRT
  - randomized low-stretch spanning tree T built on the lengths at the last rebuild (ell_ref)
  - buffer B = off-tree edges whose length left [ell_ref/2, 2 ell_ref]
  - oracle answer = best of (fundamental cycles of T with current lengths, exact min ratio on G_B)
  - rebuild (fresh randomness) when |B| >= m / beta
Modes
  adaptive  : IPM step uses the oracle's cycle (the real setting)
  oblivious : IPM step uses the exact global min-ratio cycle; trajectory independent of the tree,
              the tree is only maintained and measured (the setting the oblivious analysis covers)
Measured every --meas steps (witness c = f* - f):
  q_orc      oracle ratio / OPT                    (1 = perfect)
  S_maint    witness-weighted average stretch of the maintained tree
  S_fresh    same for a fresh random tree on the current lengths (ideal oblivious baseline)
  drift_shr  share of the witness tree-path length lying on tree edges whose length grew >= 2x
             since the rebuild (the "Cell (2,2)" mechanism)
  gamma_nb   stretch of non-buffer witness mass; Thm 2.1 promises q_orc >= 1 / (3 + 2 gamma_nb)
"""
import argparse
import csv
import time

import numpy as np

from core import (make_instance, incidence, optimal_flow, min_ratio_lp, random_lsst, Tree,
                  vtbrt_level1, vtbrt_forest, forest_components, Potential)


def witness_stats(T, w, ell, ell_ref, dT, buf_mask):
    off = ~T.in_tree
    base = float(w @ ell)
    if base <= 0:
        return dict(S=1.0, gamma_nb=0.0, drift_shr=0.0)
    S = (float(w[off] @ dT[off]) + float(w[T.in_tree] @ ell[T.in_tree])) / base
    nb = ~buf_mask                      # Thm 2.1: all non-buffer edges, tree edges have dT = ell
    dTt = np.where(T.in_tree, ell, dT)
    gamma_nb = float(w[nb] @ dTt[nb]) / base
    loads = T.loads(w)
    child = np.where(T.parent >= 0)[0]
    pe = T.pedge[child]
    contrib = loads[child] * ell[pe]
    tot = contrib.sum()
    drifted = ell[pe] >= 2 * ell_ref[pe]
    return dict(S=S, gamma_nb=gamma_nb, drift_shr=float(contrib[drifted].sum() / tot) if tot > 0 else 0.0)


def run(kind, size, seed, mode, beta, max_steps, meas, target, out, policy):
    n, E, c, f0 = make_instance(kind, size, seed)
    m = len(E)
    B = incidence(n, E)
    fs = optimal_flow(n, E, c, f0)
    pot = Potential(c, float(c @ fs), m)
    rng_tree = np.random.default_rng(1000 + seed)
    rng_fresh = np.random.default_rng(2000 + seed)
    f = f0.copy()
    gap0 = pot.gap(f)
    g, ell = pot.grad_len(f)

    def rebuild(ell):
        T = Tree(n, E, random_lsst(n, E, ell, rng_tree))
        return T, ell.copy(), np.zeros(n)

    T, ell_ref, usage = rebuild(ell)
    rebuilds, since, t0 = 0, 0, time.time()
    rows = []
    for step in range(max_steps):
        g, ell = pot.grad_len(f)
        gap = pot.gap(f)
        if gap <= target * gap0:
            break
        drift = ell / ell_ref
        moved = (drift > 2) | (drift < 0.5)
        child = T.parent >= 0
        cut = np.zeros(n, bool)
        if policy == "cut":
            cut[child] = moved[T.pedge[child]]
        comp = forest_components(T, cut)
        cross = (~T.in_tree) & (comp[E[:, 0]] != comp[E[:, 1]])
        buf_mask = (~T.in_tree) & moved
        if policy == "cut":
            buf_mask = buf_mask | cross
            buf_mask[T.pedge[cut]] = True
        trigger = int((moved.sum() if policy == "all" else buf_mask.sum()))
        if trigger >= m / beta:
            T, ell_ref, usage = rebuild(ell)
            rebuilds += 1
            since = 0
            buf_mask = np.zeros(m, bool)
            cut = np.zeros(n, bool)
            cross = np.zeros(m, bool)
        gain, length, dT, D, phi = T.fundamental(ell, g)
        ratio_f = -np.abs(gain) / length          # either orientation of each fundamental cycle
        ratio_f[cross] = np.inf
        ratio_f[T.in_tree] = np.inf
        e_best = int(np.argmin(ratio_f))
        r_fund = float(ratio_f[e_best])
        if policy == "cut" and cut.any():
            r_buf, x_buf, kB = vtbrt_forest(T, cut, np.where(buf_mask)[0], ell, g, D, phi)
        else:
            r_buf, x_buf, kB = vtbrt_level1(T, np.where(buf_mask)[0], ell, g, D, phi)
        if r_buf < r_fund:
            r_orc, x_orc, src = r_buf, x_buf, 1
        else:
            x_orc = T.cycle_vec(e_best) * (-1.0 if gain[e_best] > 0 else 1.0)
            x_orc /= float(ell @ np.abs(x_orc))
            r_orc, src = r_fund, 0
        need_opt = mode == "oblivious" or step % meas == 0
        if need_opt:
            opt, x_opt = min_ratio_lp(n, E, g, ell, B)
        x = x_orc if mode == "adaptive" else x_opt
        if mode == "adaptive":
            touched = np.abs(x[T.pedge[T.parent >= 0]]) > 1e-12
            usage[np.where(T.parent >= 0)[0][touched]] += 1
        if step % meas == 0:
            wv = fs - f
            w = np.abs(wv)
            r_wit = float(g @ wv) / float(ell @ w)
            st = witness_stats(T, w, ell, ell_ref, dT, buf_mask)
            fresh_S, fresh_q = [], []
            for _ in range(2):
                Tf = Tree(n, E, random_lsst(n, E, ell, rng_fresh))
                gf, lf, dTf, _, _ = Tf.fundamental(ell, g)
                fresh_S.append(witness_stats(Tf, w, ell, ell, dTf, np.zeros(m, bool))["S"])
                fresh_q.append(float(np.min(-np.abs(gf[~Tf.in_tree]) / lf[~Tf.in_tree])) / opt if opt < 0 else 1.0)
            tree_drift = ell[T.pedge[T.parent >= 0]] / ell_ref[T.pedge[T.parent >= 0]]
            # path-count load: how many off-tree edges route through each tree edge (by child vertex)
            cnt_load = T.loads((~T.in_tree).astype(float))
            ch = np.where(T.parent >= 0)[0]
            drifted_ch = ch[(ell[T.pedge[ch]] >= 2 * ell_ref[T.pedge[ch]]) | (ell[T.pedge[ch]] <= 0.5 * ell_ref[T.pedge[ch]])]
            load_all = float(cnt_load[ch].mean())
            load_drift = float(cnt_load[drifted_ch].mean()) if len(drifted_ch) else np.nan
            load_rank = float(np.mean([(cnt_load[ch] < cnt_load[x]).mean() for x in drifted_ch])) if len(drifted_ch) else np.nan
            rows.append(dict(step=step, gap_rel=gap / gap0, min_slack=float(np.minimum(f, 1 - f).min()),
                             ell_ratio=float(ell.max() / ell.min()), opt=opt,
                             q_orc=r_orc / opt if opt < 0 else 1.0, q_fund=r_fund / opt if opt < 0 else 1.0,
                             src=src, buf=int(buf_mask.sum()), GB_edges=kB, n_cut=int(cut.sum()), n_cross=int(cross.sum()), rebuilds=rebuilds, since=since,
                             S_maint=st["S"], S_fresh=float(np.mean(fresh_S)), q_fresh=float(np.mean(fresh_q)),
                             r_wit=r_wit, q_wit=r_orc / r_wit if r_wit < 0 else np.nan,
                             gamma_nb=st["gamma_nb"], thm21_lb=1.0 / (3 + 2 * st["gamma_nb"]),
                             drift_shr=st["drift_shr"], tree_drift_max=float(tree_drift.max()),
                             usage_max=int(usage.max()), load_all=load_all, load_drift=load_drift,
                             load_rank=load_rank, n_drift_tree=len(drifted_ch), secs=time.time() - t0))
        f, eta = pot.step(f, x)
        since += 1
        if eta == 0.0:
            rows.append(dict(step=step, gap_rel=gap / gap0, stalled=1))
            break
    keys = sorted({k for r in rows for k in r})
    with open(out, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        wr.writerows(rows)
    last = [r for r in rows if "S_maint" in r][-1]
    print(f"{kind}{size} seed={seed} {mode:9s} {policy:7s} steps={step} gap_rel={pot.gap(f)/gap0:.1e} rebuilds={rebuilds} "
          f"last: q_orc={last['q_orc']:.3f} S_maint={last['S_maint']:.2f} S_fresh={last['S_fresh']:.2f} "
          f"time={time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", default="grid")
    ap.add_argument("--size", type=int, default=10)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--mode", default="adaptive", choices=["adaptive", "oblivious"])
    ap.add_argument("--beta", type=float, default=8.0)
    ap.add_argument("--max_steps", type=int, default=15000)
    ap.add_argument("--meas", type=int, default=25)
    ap.add_argument("--target", type=float, default=1e-3)
    ap.add_argument("--out", required=True)
    ap.add_argument("--policy", default="offtree", choices=["offtree", "all", "cut"])
    a = ap.parse_args()
    run(a.kind, a.size, a.seed, a.mode, a.beta, a.max_steps, a.meas, a.target, a.out, a.policy)
