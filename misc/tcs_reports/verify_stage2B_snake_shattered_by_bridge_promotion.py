"""
TESTING WHETHER SUPER-SCALE B + BRIDGE PROMOTION (THEOREM 20.1) SHATTERS THE HAMILTONIAN SNAKE!
On the exact k x k 2D-grid Alternating-Column central-path state f_t = 0.5 + 0.48 * Delta_col
(ell_horiz = 4.0, ell_vert ~ 52.0 > B * 4 = 32.0):
- Pure MST/MSF collapses into a Hamiltonian snake with wit_load = Theta(sqrt(n))!
- Super-scale B=8 + Theorem 20.1 Bridge Promotion sees that G_0 consists of k horizontal paths
  (ALL edges are bridges of G_0!), chops them into length <= 2*B segments, promotes cut bridges
  to scale 1, and builds a low-stretch tree on the coarsened scale-1 grid!
"""

import math
import numpy as np
from verify_stage2B_real_ipm_snake_counterexample import build_column_snake_instance
from verify_stage2B_dynamic_multiscale_and_grid import apply_bridge_promotion_on_scale0
from verify_stage2B_multiscale_dense_ipm import build_multiscale_union_tree, evaluate_tree_metrics


def main():
    print("=" * 98)
    print("SHATTERING THE HAMILTONIAN SNAKE WITH SUPER-SCALE B + BRIDGE PROMOTION (Thm 20.1)!")
    print("=" * 98)
    for k in [12, 16, 20, 30, 40]:
        n, edges, _, delta_wit, c_vec = build_column_snake_instance(k)
        m = len(edges)
        f_cp = 0.5 + 0.48 * delta_wit  # ell_horiz = 4.0, ell_vert ~ 52.0 > 8 * 4.0 = 32.0!
        alpha = 1.0 / (50.0 * math.log(m * 100.0))
        sp, sm = 1.0 - f_cp, f_cp
        ell_cp = sp ** (-1.0 - alpha) + sm ** (-1.0 - alpha)
        g_cp = 10.0 * c_vec + alpha * (sp ** (-1.0 - alpha) - sm ** (-1.0 - alpha))

        # 1. Pure MST (Snake!)
        order = sorted(range(m), key=lambda i: ell_cp[i])
        p_uf = list(range(n))

        def find(x):
            while p_uf[x] != x:
                p_uf[x] = p_uf[p_uf[x]]
                x = p_uf[x]
            return x

        mst_e = []
        for i in order:
            u, v = edges[i]
            ru, rv = find(u), find(v)
            if ru != rv:
                p_uf[ru] = rv
                mst_e.append(i)
        st_mst, max_mst, wl_mst, _ = evaluate_tree_metrics(n, edges, mst_e, g_cp, ell_cp, delta_wit)

        # 2. Super-scale B=8 + Theorem 20.1 Bridge Promotion on G_0!
        ell_prom, n_prom, d_bef, d_aft = apply_bridge_promotion_on_scale0(n, edges, ell_cp, B=8.0)
        tree_prom, _, _ = build_multiscale_union_tree(n, edges, ell_prom, B=8.0)
        st_pr, max_pr, wl_pr, _ = evaluate_tree_metrics(n, edges, tree_prom, g_cp, ell_cp, delta_wit)

        print(
            f"  {k:2d}x{k:2d} (n={n:4d}) | G_0 diam: {d_bef:2d}->{d_aft:2d} (prom={n_prom:3d}) | "
            f"Pure MST Snake: wit_load={wl_mst:5.2f}x (max_st={max_mst:5.1f}) | "
            f"Thm 20.1 Bridge-Promoted: wit_load={wl_pr:5.2f}x (max_st={max_pr:5.1f})"
        )


if __name__ == "__main__":
    main()
