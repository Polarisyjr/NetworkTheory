"""
Target Beta — Experiment 1b (Path B1 Sharp Theorem Verification):
Exact Verification of the Adaptive Shift-Peeling Attack & Cluster Self-Protection Law
on a Real l1-IPM Coupled to a Flat Multi-Scale Random-Shift ES-Trie.

Tests:
  1. Pure Hub ShiftPeeler(r=0, k) for k in {8, 16, 32, 64} (averaged over 5 seeds):
     - Tracks EXACT center switches of hub u at the separating scale D=2.0,
       AND exact ES-tree scan work = sum_{switches of v} deg(v)!
     - Theory:
         Oblivious Replay:   E[switches(u)] <= H_k ~ ln(k),  ES-work ~ O(k ln k).
         Adaptive l1-IPM:    E[switches(u)] = Theta(k) (~ k/2 - 1), ES-work = Theta(k^2) = Theta(m^2)!
  2. Self-Protection Law Verification on ShiftPeeler(r, k=32) for r in {0, 1, 2, 4, 8, 16}:
     - Theory: E[# external c_i beating max_{x in U} delta_x] ~ k / (r + 2)
       (so adding r zero-distance leaves to u caps switches of U to ~ k / (r+2),
       keeping total leaf switches r * k/(r+2) <= k, while hub ES-scan work for r=0 is STILL Theta(k^2)!).
  3. Defense Red-Team: K-Copy Randomized Selection (K = 1, 2, 4, 8) on ShiftPeeler(r=0, k=32):
     - Theory: Total ES-tree scan work across all K copies stays Theta(k^2) (K cancels: K * (k/K) * deg(u) = k^2!).
"""

import math
import heapq
from collections import defaultdict
import numpy as np
from scipy.optimize import linprog

from exp1_b1_es_trie_ipm import (
    make_graph_instance,
    solve_exact_mcf,
    MultiScaleRandomShiftESTrie,
)


def run_peeler_experiment(r, k, K_copies=1, seed=0, eta=0.22):
    """
    Fast, exact real l1-IPM coupled to K_copies independent Flat Multi-Scale ES-Tries
    on ShiftPeeler(r, k). Tracks:
      - hub u center switches at the active separating scale (D = 2.0) and max over all scales
      - exact ES-tree edge-scan work = sum_{all scales, all v} (switches(s, v) * deg(v))
      - exact oblivious replay of the SAME length trace on fresh independent shifts!
    """
    n, edges, caps, costs, f0, demand, BT = make_graph_instance("ShiftPeeler", r=r, k=k)
    m = len(edges)
    F_star, _ = solve_exact_mcf(costs, caps, BT, demand)

    # Vertex degrees in graph (number of incident edges scanned in an ES-tree update of vertex v)
    deg = np.zeros(n, dtype=int)
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1

    alpha = 1.0 / (4.0 * math.log(max(m, 4)))
    f = f0.copy()
    rng_oracle = np.random.default_rng(seed + 5555)

    def compute_grad_len(f_curr):
        s_plus = np.maximum(caps - f_curr, 1e-12)
        s_minus = np.maximum(f_curr, 1e-12)
        gap = max(float(np.dot(costs, f_curr)) - F_star, 1e-9)
        grad = (20.0 * m / gap) * costs + alpha * (
            s_plus ** (-1.0 - alpha) - s_minus ** (-1.0 - alpha)
        )
        lengths = s_plus ** (-1.0 - alpha) + s_minus ** (-1.0 - alpha)
        return grad, lengths, gap

    grad, lengths, init_gap = compute_grad_len(f)

    # Use focused scales around the graph's length range (D in {0.25, 0.5, 1, 2, 4, 8, 16, 32, 64})
    # — identical algorithm, just omitting empty scales 2^{-6} and 2^{18} for speed.
    class FocusedESTrie(MultiScaleRandomShiftESTrie):
        def __init__(self, n_, edges_, init_lengths_, seed_=0):
            self.n = n_
            self.edges = edges_
            self.m = len(edges_)
            self.rng = np.random.default_rng(seed_)
            self.adj = [[] for _ in range(n_)]
            for idx, (u_, v_) in enumerate(edges_):
                self.adj[u_].append((v_, idx))
                self.adj[v_].append((u_, idx))
            self.scales = list(range(-2, 8))  # D = 0.25 .. 128
            self.num_scales = len(self.scales)
            self.D = [2.0 ** j for j in self.scales]
            self.beta = max(1.0, math.log(max(n_, 2)))
            self.shifts = np.zeros((self.num_scales, n_), dtype=float)
            for s_idx, Dj in enumerate(self.D):
                self.shifts[s_idx] = self.rng.exponential(scale=Dj / self.beta, size=n_)
            self.bucket_lengths = self._quantize(init_lengths_)
            self.prev_centers = np.full((self.num_scales, n_), -1, dtype=int)
            self.parent_edge = np.full((self.num_scales, n_), -1, dtype=int)
            self.parent_node = np.full((self.num_scales, n_), -1, dtype=int)
            self.switches_per_vertex = np.zeros(n_, dtype=int)
            self.switches_per_scale = np.zeros(self.num_scales, dtype=int)
            self.switches_per_scale_vertex = np.zeros((self.num_scales, n_), dtype=int)
            self.num_bucket_updates = 0
            self._recompute_all_scales(count_switches=False)
            self._build_trie_witness_routes()

    tries = [FocusedESTrie(n, edges, lengths, seed_=seed + 101 * c) for c in range(K_copies)]
    # Index of separating scale D = 2.0 (j = 1 -> scales[-2,-1,0,1,...] -> index 3)
    sep_idx = tries[0].scales.index(1)

    length_trace = [lengths.copy()]
    # Count how many spokes ever crossed ell > 2.0 (got deleted from G_{<= 2.0})
    spoke_indices = [2 * i for i in range(k)]  # edges (u, c_i)

    max_steps = 120 * k
    steps_taken = 0
    for _ in range(max_steps):
        grad, lengths, gap = compute_grad_len(f)
        if gap <= 1e-2 * init_gap:
            break
        # Check if all k spokes already left G_{<= 2.0}
        if np.all(lengths[spoke_indices] > 2.05):
            break

        copy_idx = int(rng_oracle.integers(0, K_copies))
        ratio, cyc, _ = tries[copy_idx].best_min_ratio_cycle(grad, lengths)
        if cyc is None or ratio < 1e-12:
            break
        assert float(np.max(np.abs(BT @ cyc))) < 1e-8

        l1_norm = float(np.sum(lengths * np.abs(cyc)))
        delta = (eta / l1_norm) * cyc
        max_frac = 1.0
        for eidx in range(m):
            if delta[eidx] > 0:
                max_frac = min(max_frac, 0.48 * (caps[eidx] - f[eidx]) / delta[eidx])
            elif delta[eidx] < 0:
                max_frac = min(max_frac, 0.48 * f[eidx] / (-delta[eidx]))
        if max_frac < 1.0:
            delta *= max_frac

        f = f + delta
        steps_taken += 1

        _, new_lengths, _ = compute_grad_len(f)
        any_changed = False
        for tr in tries:
            if tr.update_lengths(new_lengths):
                any_changed = True
        if any_changed:
            length_trace.append(new_lengths.copy())

    spokes_peeled = int(np.sum(lengths[spoke_indices] > 2.0))
    # Adaptive metrics at separating scale D=2.0 and total ES-scan work
    adapt_u_sep = float(np.mean([tr.switches_per_scale_vertex[sep_idx, 0] for tr in tries]))
    adapt_u_maxsc = float(np.mean([np.max(tr.switches_per_scale_vertex[:, 0]) for tr in tries]))
    # ES-tree scan work at D=2.0 (each switch of vertex v scans deg(v) edges)
    adapt_work_sep_all = int(
        sum(int(np.sum(tr.switches_per_scale_vertex[sep_idx] * deg)) for tr in tries)
    )
    adapt_work_sep_per_copy = adapt_work_sep_all / K_copies

    # Oblivious replay (5 independent shift trials)
    obl_u_seps = []
    obl_work_seps = []
    for t in range(5):
        otr = FocusedESTrie(n, edges, length_trace[0], seed_=seed + 7000 + 41 * t)
        for lg in length_trace[1:]:
            otr.update_lengths(lg)
        obl_u_seps.append(int(otr.switches_per_scale_vertex[sep_idx, 0]))
        obl_work_seps.append(int(np.sum(otr.switches_per_scale_vertex[sep_idx] * deg)))

    return {
        "n": n,
        "m": m,
        "steps": steps_taken,
        "spokes_peeled": spokes_peeled,
        "adapt_u_sep": adapt_u_sep,
        "obliv_u_sep": float(np.mean(obl_u_seps)),
        "adapt_work_sep_per_copy": adapt_work_sep_per_copy,
        "adapt_work_sep_all": adapt_work_sep_all,
        "obliv_work_sep": float(np.mean(obl_work_seps)),
    }


def main():
    print("=" * 112)
    print("EXP 1b (PATH B1 SHARP THEOREM): ADAPTIVE SHIFT-PEELING ATTACK & SELF-PROTECTION LAW")
    print("=" * 112)

    # -----------------------------------------------------------------------
    # TEST 1: Pure Hub ShiftPeeler(r=0, k) scaling k = 8, 16, 32, 64 (avg over 5 seeds)
    # -----------------------------------------------------------------------
    print("\n[TEST 1] Pure Hub ShiftPeeler(r=0, k): Breaking Harmonic ln(k) -> Theta(k) switches & Theta(k^2) ES-work!")
    print("  (Averaged over 5 independent random seeds per k; separating scale D = 2.0)")
    print("-" * 112)
    print(
        f"{'k':>4} {'n':>4} {'m':>4} {'Peeled':>7} {'ln(k)':>6} | "
        f"{'Obliv Sw(u)':>11} {'Adapt Sw(u)':>11} {'Sw(u)/k':>8} {'Blowup':>7} | "
        f"{'Obliv ES-Work':>13} {'Adapt ES-Work':>13} {'WorkRat':>8}"
    )
    print("-" * 112)

    rows = []
    for k in [8, 16, 32, 64]:
        seeds = [10, 20, 30, 40, 50]
        outs = [run_peeler_experiment(r=0, k=k, K_copies=1, seed=sd) for sd in seeds]
        peeled = float(np.mean([o["spokes_peeled"] for o in outs]))
        o_sw = float(np.mean([o["obliv_u_sep"] for o in outs]))
        a_sw = float(np.mean([o["adapt_u_sep"] for o in outs]))
        o_wk = float(np.mean([o["obliv_work_sep"] for o in outs]))
        a_wk = float(np.mean([o["adapt_work_sep_per_copy"] for o in outs]))
        rows.append((k, o_sw, a_sw, o_wk, a_wk))
        print(
            f"{k:>4d} {outs[0]['n']:>4d} {outs[0]['m']:>4d} {peeled:>6.1f}/{k:<2d} {math.log(k):>6.2f} | "
            f"{o_sw:>11.2f} {a_sw:>11.2f} {a_sw/k:>8.2f} {a_sw/max(o_sw,1e-9):>6.2f}x | "
            f"{o_wk:>13.1f} {a_wk:>13.1f} {a_wk/max(o_wk,1e-9):>7.2f}x"
        )

    k0, osw0, asw0, owk0, awk0 = rows[0]
    k3, osw3, asw3, owk3, awk3 = rows[-1]
    exp_sw = math.log(asw3 / max(asw0, 1e-9)) / math.log(k3 / k0)
    exp_wk = math.log(awk3 / max(awk0, 1e-9)) / math.log(k3 / k0)
    exp_owk = math.log(owk3 / max(owk0, 1e-9)) / math.log(k3 / k0)
    print("-" * 112)
    print(
        f"  Empirical scaling (k={k0}->{k3}): "
        f"Adapt Sw(u) ~ k^{exp_sw:.2f} (Theory: k^1.00), "
        f"Adapt ES-Work ~ k^{exp_wk:.2f} (Theory: k^2.00 = Omega(m^2)!), "
        f"Obliv ES-Work ~ k^{exp_owk:.2f} (Theory: k log k)"
    )

    # -----------------------------------------------------------------------
    # TEST 2: Self-Protection Law on ShiftPeeler(r, k=32) for r in {0, 1, 2, 4, 8, 16}
    # -----------------------------------------------------------------------
    print("\n[TEST 2] Cluster Self-Protection Law on ShiftPeeler(r, k=32): E[Sw(u)] ~ k / (r + 2)")
    print("-" * 112)
    print(f"{'r (leaves)':>10} {'k':>4} | {'Theory k/(r+2)':>15} {'Measured Adapt Sw(u)':>20} {'Obliv Sw(u)':>12} {'Adapt ES-Work':>14}")
    print("-" * 112)
    for r in [0, 1, 2, 4, 8, 16]:
        outs = [run_peeler_experiment(r=r, k=32, K_copies=1, seed=100 + sd) for sd in [1, 2, 3, 4, 5]]
        a_sw = float(np.mean([o["adapt_u_sep"] for o in outs]))
        o_sw = float(np.mean([o["obliv_u_sep"] for o in outs]))
        a_wk = float(np.mean([o["adapt_work_sep_per_copy"] for o in outs]))
        print(f"{r:>10d} {32:>4d} | {32.0/(r+2):>15.2f} {a_sw:>20.2f} {o_sw:>12.2f} {a_wk:>14.1f}")

    # -----------------------------------------------------------------------
    # TEST 3: Defense Red-Team — K-Copy Randomized Selection (K=1,2,4,8) on ShiftPeeler(r=0, k=32)
    # -----------------------------------------------------------------------
    print("\n[TEST 3] Defense Red-Team: K-Copy Randomized Selection on ShiftPeeler(r=0, k=32)")
    print("  (Theory: per-copy Sw(u) drops ~ 1/K, but TOTAL ES-Work across all K copies stays invariant Theta(k^2)!)")
    print("-" * 112)
    print(f"{'K copies':>10} | {'Avg Sw(u)/copy':>15} {'TOTAL Sw(u) all K':>18} {'TOTAL ES-Work all K':>20} {'Obliv 1-copy ES-Work':>21}")
    print("-" * 112)
    for K in [1, 2, 4, 8]:
        outs = [run_peeler_experiment(r=0, k=32, K_copies=K, seed=200 + sd) for sd in [1, 2, 3]]
        sw_pc = float(np.mean([o["adapt_u_sep"] for o in outs]))
        sw_all = sw_pc * K
        wk_all = float(np.mean([o["adapt_work_sep_all"] for o in outs]))
        owk = float(np.mean([o["obliv_work_sep"] for o in outs]))
        print(f"{K:>10d} | {sw_pc:>15.2f} {sw_all:>18.1f} {wk_all:>20.1f} {owk:>21.1f}")

    print("=" * 112)
    print("ALL EXP 1b TESTS COMPLETED SUCCESSFULLY.")
    print("=" * 112)


if __name__ == "__main__":
    main()
