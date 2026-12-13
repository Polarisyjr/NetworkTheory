"""Step-by-step numerical check of theory/01 (Lemma A, Lemma M, Lemma B) on a real adaptive trajectory.
Data structure: forest-cut VT-BRT with NO off-tree buffering (theory/01 §1), rebuild every K = m steps
or when the oracle ratio falls below the detection threshold."""
import sys

import numpy as np

from core import (make_instance, incidence, optimal_flow, random_lsst, Tree, vtbrt_forest,
                  forest_components, Potential)


def run(kind, size, seed, steps):
    n, E, c, f0 = make_instance(kind, size, seed)
    m = len(E)
    fs = optimal_flow(n, E, c, f0)
    pot = Potential(c, float(c @ fs), m)
    rng = np.random.default_rng(seed + 7)
    f = f0.copy()
    wall = (np.abs(fs) < 1e-9) | (np.abs(fs - 1) < 1e-9)
    worst = dict(lemA=0.0, lemM=np.inf, lemB=np.inf, cor=-np.inf)
    t_reb, N_s, eta_sum = 0, None, 0.0
    for t in range(steps):
        g, ell = pot.grad_len(f)
        if N_s is None or t - t_reb >= m:
            T = Tree(n, E, random_lsst(n, E, ell, rng))
            ell_ref = ell.copy()
            D0, _ = T.potentials(ell_ref, np.zeros(m))
            d_ref = D0[E[:, 0]] + D0[E[:, 1]] - 2 * D0[T.lca_e]
            t_reb, eta_sum = t, 0.0
            N_s = None
        child = np.where(T.parent >= 0)[0]
        dr = ell[T.pedge[child]] / ell_ref[T.pedge[child]]
        cut = np.zeros(n, bool)
        cut[child[(dr > 2) | (dr < 0.5)]] = True
        comp = forest_components(T, cut)
        S = (~T.in_tree) & (comp[E[:, 0]] == comp[E[:, 1]])
        buf = np.where(((~T.in_tree) & ~S))[0]
        buf = np.concatenate([buf, T.pedge[cut]]).astype(np.int64)
        Ds = fs - f
        N_t = float(np.abs(Ds[S]) @ d_ref[S])
        W_t = float(ell @ np.abs(Ds))
        if N_s is None:
            N_s = N_t
        gain, length, dT, D, phi = T.fundamental(ell, g)
        rf = -np.abs(gain) / length
        rf[~S] = np.inf
        e = int(np.argmin(rf))
        r_best = float(rf[e])
        x_b = None
        if len(buf):
            r_b, x_b, _ = vtbrt_forest(T, cut, buf, ell, g, D, phi)
            if r_b < r_best:
                r_best = r_b
            else:
                x_b = None
        # Lemma M
        worst["lemM"] = min(worst["lemM"], abs(r_best) / (abs(float(g @ Ds)) / (W_t + 4 * N_t)))
        # Lemma B (wall edges only)
        worst["lemB"] = min(worst["lemB"], float(ell[wall] @ np.abs(Ds[wall])) / wall.sum())
        # corollary: N_t <= N_s + 2 * sum eta
        worst["cor"] = max(worst["cor"], N_t - (N_s + 2 * eta_sum))
        if x_b is not None:
            x = x_b
            sel = None
        else:
            x = T.cycle_vec(e) * (-1.0 if gain[e] > 0 else 1.0)
            x /= float(ell @ np.abs(x))
            sel = e
        f_new, eta = pot.step(f, x)
        if eta == 0:
            break
        eta_sum += eta
        if sel is not None:   # Lemma A: one-step increase of N restricted to the same S
            N_new = float(np.abs((fs - f_new)[S]) @ d_ref[S])
            worst["lemA"] = max(worst["lemA"], (N_new - N_t) / eta)
        f = f_new
    print(f"{kind}{size} seed={seed} steps={t+1} gap_rel={pot.gap(f)/pot.gap(f0):.1e} wall_edges={int(wall.sum())}/{m}: "
          f"max dN/eta={worst['lemA']:.3f} (<=2)  min ratio/MediantLB={worst['lemM']:.3f} (>=1)  "
          f"min W_wall/#wall={worst['lemB']:.3f} (>=1)  max N_t-(N_s+2sum eta)={worst['cor']:.2e} (<=0)", flush=True)


if __name__ == "__main__":
    for kind, size in [("grid", 8), ("reg4", 64)]:
        for seed in (0, 1):
            run(kind, size, seed, int(sys.argv[1]) if len(sys.argv) > 1 else 3000)
