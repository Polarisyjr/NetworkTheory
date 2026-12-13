"""Exactness checks for lab/core.py (run before any experiment)."""
import sys
import numpy as np
import networkx as nx
from core import (make_instance, incidence, optimal_flow, min_ratio_lp, random_lsst, Tree,
                  vtbrt_level1, vtbrt_forest, forest_components, Potential)


def avg_stretch(tree, ell):
    _, _, dT, _, _ = tree.fundamental(ell, np.zeros_like(ell))
    return float(np.mean(dT / ell))


def main():
    rng = np.random.default_rng(1)
    for kind, size in [("grid", 8), ("reg4", 60), ("grid", 12)]:
        n, E, c, f0 = make_instance(kind, size, seed=3)
        m = len(E)
        B = incidence(n, E)
        fs = optimal_flow(n, E, c, f0)
        assert np.abs(B @ (fs - f0)).max() < 1e-9
        pot = Potential(c, float(c @ fs), m)
        # move to a random interior point with heterogeneous lengths
        f = f0.copy()
        for _ in range(60):
            g, ell = pot.grad_len(f)
            val, x = min_ratio_lp(n, E, g, ell, B)
            f, eta = pot.step(f, x)
        g, ell = pot.grad_len(f)
        # 1. tree validity and stretch versus MST / shortest-path tree baselines
        ids = random_lsst(n, E, ell, rng)
        assert len(ids) == n - 1 and len(set(ids)) == n - 1
        T = Tree(n, E, ids)
        G = nx.Graph()
        for e, (a, b) in enumerate(E):
            G.add_edge(int(a), int(b), w=float(ell[e]), id=e)
        mst = [d["id"] for _, _, d in nx.minimum_spanning_tree(G, weight="w").edges(data=True)]
        print(f"{kind}{size}: avg stretch LSST={avg_stretch(T, ell):.2f}  MST={avg_stretch(Tree(n, E, mst), ell):.2f}"
              f"  ell range={ell.max() / ell.min():.1f}")
        # 2. fundamental cycles are exact
        gain, length, dT, D, phi = T.fundamental(ell, g)
        for e in rng.choice(np.where(~T.in_tree)[0], 20, replace=False):
            x = T.cycle_vec(e)
            assert np.abs(B @ x).max() < 1e-12
            assert abs(g @ x - gain[e]) < 1e-8 * (1 + abs(gain[e]))
            assert abs(ell @ np.abs(x) - length[e]) < 1e-8 * length[e]
        # 3. VT-BRT level 1 is exact and lifts losslessly
        opt, _ = min_ratio_lp(n, E, g, ell, B)
        off = np.where(~T.in_tree)[0]
        for bs in (3, 10, len(off) // 3):
            Bids = rng.choice(off, bs, replace=False)
            r, x, k = vtbrt_level1(T, Bids, ell, g, D, phi)
            assert np.abs(B @ x).max() < 1e-9
            lifted = (g @ x) / (ell @ np.abs(x))
            assert abs(lifted - r) < 1e-7 * (1 + abs(r)), (lifted, r)
            assert r >= opt - 1e-9
            assert k <= 5 * bs
        # 4. forest version: cut random tree edges, buffer = cut edges + crossing edges + extra
        child = np.where(T.parent >= 0)[0]
        cut = np.zeros(n, bool)
        cut[rng.choice(child, 4, replace=False)] = True
        comp = forest_components(T, cut)
        cross = (~T.in_tree) & (comp[E[:, 0]] != comp[E[:, 1]])
        Bf = np.concatenate([np.where(cross)[0], T.pedge[cut], rng.choice(off, 5, replace=False)])
        Bf = np.unique(Bf)
        r, x, k = vtbrt_forest(T, cut, Bf, ell, g, D, phi)
        assert np.abs(B @ x).max() < 1e-9
        assert abs((g @ x) / (ell @ np.abs(x)) - r) < 1e-7 * (1 + abs(r)) and r >= opt - 1e-9
        same = (~T.in_tree) & ~cross
        assert np.all(comp[E[same, 0]] == comp[E[same, 1]])
        print(f"   fundamental + VT-BRT (tree and forest) exactness OK  (OPT={opt:.4f}, forest |E(G_B)|={k}, crossing={int(cross.sum())})")
    print("SELFTEST PASSED")


if __name__ == "__main__":
    sys.exit(main())
