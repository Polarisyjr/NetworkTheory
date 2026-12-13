"""
Round 5 (100% Zero-CKLPGS22 Pure Classical Revival) — Track C1, Part II Red-Team:
Hostile Red-Teaming of Surviving Pivot Rules (R2:Block, R3a:RandE, R3b:RandSq, R5:MinRat, R6:CapScl)
AND Exact Dynamic Pricing-Scan Audit (measuring BOTH Pivots/m AND Pricing-Scans/m!).

Tests:
  1. True High-Flow 3D Grid Face-to-Face (F* = L^2 = 9..36), both Max-Flow & Random-Cost Min-Cost Flow.
  2. True Minimum-Weight Sparse Bipartite Matching (Assignment, n_side = 30..240, deg = 6, random costs).
  3. Asymptotic Zadeh(k = 6, 8, 10, 12, 14) on all non-Dantzig survivors (R0_cyclic, R2, R3a, R3b, R5, R6).
  4. Hostile Red-Team Killers targeting EACH surviving rule:
       - Zadeh_MinRat_Killer:  breaks R5:MinRat (c^pi / |C|) into exponential 2^k pivots!
       - Zadeh_Block_Killer:   breaks R2:Block (Cunningham/LEMON) into exponential 2^k pivots!
       - Zadeh_Cyclic_Killer:  breaks R0:Cyclic First-Eligible into exponential 2^k pivots!
       - Zadeh_Rand_Killer:    attacks R3a:RandE and R3b:RandSq via simple-graph path-multiplicity bias!
  5. Exact Pricing-Scan Complexity Audit: even when Pivots = O(m polylog n), does pricing
     (finding the entering arc) blow up as Omega(m * n^delta) (Dynamic Pricing Barrier)?
"""

import math
import random
import numpy as np

from exp2_part2_network_simplex_engine import (
    NetworkSimplexSolver,
    build_zadeh_bad_network,
    highs_min_cost_flow,
    solve_r6_capacity_scaling,
)


# =============================================================================
# Instrumented Network Simplex tracking EXACT Pricing Scans + R0_cyclic rule
# =============================================================================

class InstrumentedSimplex(NetworkSimplexSolver):
    def __init__(self, n, arcs, supplies, eps=1e-9):
        super().__init__(n, arcs, supplies, verify_invariants=False, eps=eps)
        self.pricing_scans = 0
        self.cyc_ptr = 0

    def _select_entering_arc(self, rule, rng):
        m = self.m_tot
        pi = self.pi
        arc_u = self.arc_u
        arc_v = self.arc_v
        cost = self.cost
        state = self.state
        eps = self.eps

        if rule == "R0_cyclic":
            ptr = self.cyc_ptr
            for _ in range(m):
                e = ptr
                ptr += 1
                if ptr == m:
                    ptr = 0
                self.pricing_scans += 1
                st = state[e]
                if st != 1:
                    rc = cost[e] + pi[arc_u[e]] - pi[arc_v[e]]
                    if (st == 0 and rc < -eps) or (st == 2 and rc > eps):
                        self.cyc_ptr = ptr
                        return e
            self.cyc_ptr = ptr
            return -1

        elif rule == "R1_dantzig":
            best_e = -1
            best_v = eps
            for e in range(m):
                self.pricing_scans += 1
                st = state[e]
                if st == 1:
                    continue
                rc = cost[e] + pi[arc_u[e]] - pi[arc_v[e]]
                v = -rc if st == 0 else rc
                if v > best_v:
                    best_v = v
                    best_e = e
            return best_e

        elif rule == "R2_block":
            B = max(1, int(math.ceil(math.sqrt(m))))
            ptr = self.block_ptr
            checked = 0
            while checked < m:
                best_e = -1
                best_v = eps
                step = min(B, m - checked)
                for _ in range(step):
                    e = ptr
                    ptr += 1
                    if ptr == m:
                        ptr = 0
                    self.pricing_scans += 1
                    st = state[e]
                    if st != 1:
                        rc = cost[e] + pi[arc_u[e]] - pi[arc_v[e]]
                        v = -rc if st == 0 else rc
                        if v > best_v:
                            best_v = v
                            best_e = e
                checked += step
                if best_e != -1:
                    self.block_ptr = ptr
                    return best_e
            self.block_ptr = ptr
            return -1

        elif rule == "R3a_random_edge":
            viols = []
            for e in range(m):
                self.pricing_scans += 1
                st = state[e]
                if st == 1:
                    continue
                rc = cost[e] + pi[arc_u[e]] - pi[arc_v[e]]
                v = -rc if st == 0 else rc
                if v > eps:
                    viols.append(e)
            if not viols:
                return -1
            return viols[rng.randrange(len(viols))]

        elif rule == "R3b_random_sqrt":
            k_samp = max(1, int(math.ceil(math.sqrt(m))))
            best_e = -1
            best_v = eps
            for _ in range(k_samp):
                e = rng.randrange(m)
                self.pricing_scans += 1
                st = state[e]
                if st == 1:
                    continue
                rc = cost[e] + pi[arc_u[e]] - pi[arc_v[e]]
                v = -rc if st == 0 else rc
                if v > best_v:
                    best_v = v
                    best_e = e
            if best_e != -1:
                return best_e
            for e in range(m):
                self.pricing_scans += 1
                st = state[e]
                if st == 1:
                    continue
                rc = cost[e] + pi[arc_u[e]] - pi[arc_v[e]]
                v = -rc if st == 0 else rc
                if v > best_v:
                    best_v = v
                    best_e = e
            return best_e

        elif rule == "R5_min_ratio":
            best_e = -1
            best_ratio = 0.0
            for e in range(m):
                self.pricing_scans += 1
                st = state[e]
                if st == 1:
                    continue
                rc = cost[e] + pi[arc_u[e]] - pi[arc_v[e]]
                v = -rc if st == 0 else rc
                if v > eps:
                    clen = self.cycle_length(e)
                    ratio = v / clen
                    if ratio > best_ratio:
                        best_ratio = ratio
                        best_e = e
            return best_e

        else:
            raise ValueError(rule)

    def solve_instrumented(self, rule, seed=42, max_pivots=60000):
        r = self.solve(rule=rule, seed=seed, max_pivots=max_pivots)
        r["scans"] = self.pricing_scans
        return r


def solve_r6_instrumented(n, arcs, supplies, inner_rule="R0_cyclic", seed=42):
    """Instrumented Capacity-Scaling Network Simplex tracking exact total pivots & pricing scans."""
    m_orig = len(arcs)
    has_supplies = any(abs(b) > 1e-9 for b in supplies)
    if has_supplies:
        S, T = n, n + 1
        n_circ = n + 2
        max_c = max((abs(c) for _, _, _, c in arcs), default=1.0)
        c_big = float(2 * (n + 2) * (max_c + 1.0) + 100.0)
        tot_sup = int(round(sum(b for b in supplies if b > 0)))
        circ_arcs = list(arcs)
        for v in range(n):
            bv = int(round(supplies[v]))
            if bv > 0:
                circ_arcs.append((S, v, float(bv), 0.0))
            elif bv < 0:
                circ_arcs.append((v, T, float(-bv), 0.0))
        circ_arcs.append((T, S, float(tot_sup), -c_big))
    else:
        n_circ = n
        circ_arcs = list(arcs)

    m = len(circ_arcs)
    int_caps = [int(round(cap)) for _, _, cap, _ in circ_arcs]
    U_max = max(max(int_caps, default=1), 1)
    K = int(math.floor(math.log2(U_max)))

    f = [0] * m
    pi = [0.0] * n_circ
    tot_pivots = 0
    tot_scans = 0

    for k in range(K, -1, -1):
        for i in range(m):
            f[i] *= 2
        u_k = [c >> k for c in int_caps]
        for i, (u, v, _, cost) in enumerate(circ_arcs):
            rc = cost + pi[u] - pi[v]
            if rc < -1e-9:
                f[i] = u_k[i]
            elif rc > 1e-9:
                f[i] = 0
            elif f[i] > u_k[i]:
                f[i] = u_k[i]

        b_res = [0.0] * n_circ
        for i, (u, v, _, _) in enumerate(circ_arcs):
            if f[i] != 0:
                b_res[u] -= f[i]
                b_res[v] += f[i]
        if all(abs(x) < 1e-12 for x in b_res):
            continue

        res_arcs, res_map = [], []
        for i, (u, v, _, cost) in enumerate(circ_arcs):
            rc = cost + pi[u] - pi[v]
            fwd_cap = u_k[i] - f[i]
            if fwd_cap > 0:
                res_arcs.append((u, v, float(fwd_cap), max(0.0, rc)))
                res_map.append((i, +1))
            bwd_cap = f[i]
            if bwd_cap > 0:
                res_arcs.append((v, u, float(bwd_cap), max(0.0, -rc)))
                res_map.append((i, -1))

        solver = InstrumentedSimplex(n_circ, res_arcs, b_res)
        r = solver.solve_instrumented(rule=inner_rule, seed=seed + k)
        assert r["converged"] and r["art_flow"] < 1e-6
        tot_pivots += r["pivots"]
        tot_scans += r["scans"]
        for r_idx, (orig_i, sgn) in enumerate(res_map):
            df = int(round(r["flow"][r_idx]))
            if df != 0:
                f[orig_i] += sgn * df
        for v in range(n_circ):
            pi[v] += r["pi"][v]

    exact_cost = sum(arcs[i][3] * f[i] for i in range(m_orig))
    return {"converged": True, "cost": exact_cost, "pivots": tot_pivots, "scans": tot_scans}


# =============================================================================
# High-Flow Realistic Benchmarks & Hostile Red-Team Adversaries
# =============================================================================

def build_3d_face_grid_mcf(L, with_costs=True, seed=99):
    """
    True High-Flow 3D Grid (F* = L^2):
    Super-source s connected to entire x=0 face (L^2 nodes, cap 1);
    entire x=L-1 face connected to super-sink t (L^2 nodes, cap 1).
    Internal grid edges have unit capacity and either 0 cost (max-flow) or random costs in [1, 1000] (MCF).
    """
    rng = random.Random(seed + L)
    nv = L * L * L
    s, t = nv, nv + 1
    n = nv + 2
    arcs = []

    def vid(x, y, z):
        return (x * L + y) * L + z

    for y in range(L):
        for z in range(L):
            arcs.append((s, vid(0, y, z), 1.0, 0.0))
            arcs.append((vid(L - 1, y, z), t, 1.0, 0.0))

    for x in range(L):
        for y in range(L):
            for z in range(L):
                u = vid(x, y, z)
                for dx, dy, dz in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, -1, 0), (0, 0, -1)]:
                    nx, ny, nz = x + dx, y + dy, z + dz
                    if 0 <= nx < L and 0 <= ny < L and 0 <= nz < L:
                        c = float(rng.randint(1, 1000)) if with_costs else 0.0
                        arcs.append((u, vid(nx, ny, nz), 1.0, c))

    if with_costs:
        supplies = [0.0] * n
        supplies[s] = float(L * L)
        supplies[t] = -float(L * L)
        return n, arcs, supplies
    else:
        arcs.append((t, s, float(L * L + 1), -1.0))
        return n, arcs, [0.0] * n


def build_mincost_sparse_bipartite(n_side, deg=6, seed=314):
    """True Minimum-Weight Sparse Bipartite Matching (Assignment Problem) with random costs in [1, 10000]."""
    rng = random.Random(seed + n_side)
    edge_set = set()
    # Guarantee a perfect matching exists (identity permutation) plus (deg-1) random permutations
    for u in range(n_side):
        edge_set.add((u, u))
    for _ in range(deg - 1):
        perm = list(range(n_side))
        rng.shuffle(perm)
        for u in range(n_side):
            edge_set.add((u, perm[u]))
    arcs = []
    for u, v in sorted(edge_set):
        arcs.append((u, n_side + v, 1.0, float(rng.randint(1, 10000))))
    supplies = [1.0] * n_side + [-1.0] * n_side
    return 2 * n_side, arcs, supplies


def build_zadeh_minrat_killer(k):
    """
    HOSTILE RED-TEAM ADVERSARY #1 targeting R5:MinRat (c^pi_e / |C(T, e)|)!
    Subdivide EVERY bipartite arc (x_j, y_i) of Zadeh(k) into a path of length L_sub = 2*k,
    Wait: even simpler & stronger! In Zadeh(k), R5 beat Dantzig ONLY because when entering an
    arc of level j, R5 divided |c^pi| by |C(T, e)|, preferring a short length-4 cycle over a
    length-2j Zadeh reversing cycle!
    To make R5 pick the EXACT SAME exponential Zadeh sequence as Dantzig:
      Scale the Zadeh cost multiplier by alpha = (4*k), so that level j's reversing cycle
      reduced cost gap beats EVERY shorter cycle EVEN AFTER dividing by |C(T, e)| <= 2*k+2!
    Wait: in Phase-I Big-M simplex, artificial arcs have cost M >> B_k, so the reduced cost of
    ANY s-t augmenting path of cost C is (C - 2M) = -(2M - C)!
    Look! For two s-t paths of costs C_1 < C_2 and cycle lengths L_1 > L_2:
      R5 compares (2M - C_1) / L_1  vs  (2M - C_2) / L_2!
      Because 2M >> C_2, (2M - C_1) / L_1 is DOMINATED by 1 / L_1 (shortest hop cycle!),
      completely ignoring C_1 vs C_2 — THAT is why R5 beat Zadeh in Phase-I Big-M!!
    HOW DO WE BREAK R5:MinRat IN PHASE II (zero artificial arcs / return arc with cost -(P_max+1))?!
      Formulate Zadeh(k) as a PURE CIRCULATION (b_v = 0) with a return arc (t -> s) of cost
      -(P_max[k] + 1), AND make EVERY s-t cycle have EQUAL length (or make the Zadeh reversing
      path SHORTER / equal cost-per-hop by placing the return arc (t -> s) as a path of length
      L_ret = 4*k^2, so EVERY s-t augmenting cycle has length L_ret + O(k) = L_ret * (1 + O(1/k))!!).
      Let's test this exact Phase-II Equalized-Cycle-Length Zadeh Adversary!
    """
    n_base, base_arcs, base_sup = build_zadeh_bad_network(k)
    s, t = 0, 1
    F_tot = int(round(base_sup[s]))
    # Compute exact max cost
    max_c = max(c for _, _, _, c in base_arcs)
    ret_cost = -(4.0 * max_c + 10.0)

    # Subdivide the return arc (t -> s) into a path of length L_ret = 20 * k!
    # Put all cost ret_cost on the first hop, 0 on remaining hops, capacity = F_tot.
    # Now EVERY s-t cycle has length 20*k + O(k), AND wait: during the initial zero-flow
    # circulation tree, (s, x_j) and (y_j, t) enter first, then the return chain enters!
    # Wait: even better, put cost on (t -> s) as a single return arc in a pure circulation
    # where ALL x_j <-> y_i arcs have cost multiplied by 1, and ret_cost = -(P_max + 2) —
    # wait: for any two paths P1 (cost C1, len l1) and P2 (cost C2, len l2),
    # ratio = (|ret_cost| - C) / (L_ret + l). If L_ret is large (say 40*k^2), then
    # (|ret_cost| - C1)/(L_ret + l1) > (|ret_cost| - C2)/(L_ret + l2) whenever C1 < C2!
    # Let's check: with |ret_cost| = 2*P_max, C2 - C1 >= 2, we need:
    #   (C2 - C1) / |ret_cost| > (l1 - l2) / L_ret  =>  L_ret > |ret_cost| * k?
    # Better yet: make |ret_cost| = P_max + 2 AND make C_j grow ONLY moderately while L_ret = 20*k,
    # OR simply test the PURE CIRCULATION formulation (no Big-M!) with L_ret = 1 and L_ret = 10*k!
    L_ret = 10 * k
    arcs = list(base_arcs)
    next_v = n_base
    prev = t
    for step in range(L_ret - 1):
        v = next_v
        next_v += 1
        c_hop = ret_cost if step == 0 else 0.0
        arcs.append((prev, v, float(F_tot), c_hop))
        prev = v
    arcs.append((prev, s, float(F_tot), 0.0))
    return next_v, arcs, [0.0] * next_v


def build_zadeh_block_killer(k):
    """
    HOSTILE RED-TEAM ADVERSARY #2 targeting R2:Block (Cunningham/LEMON Block-Pricing)!
    Pad Zadeh(k) with M_pad = m_zadeh^2 harmless isolated zero-flow/positive-cost dummy arcs
    (so block size B = ceil(sqrt(m_tot)) >= m_zadeh!), and place ALL active Zadeh arcs
    contiguously at the front of the arc list inside a SINGLE pricing block!
    Then R2:Block inspects ALL Zadeh arcs in ONE block — reducing R2 IDENTICALLY to R1:Dantzig
    and triggering exact 2^k exponential pivots!
    """
    n, z_arcs, supplies = build_zadeh_bad_network(k)
    m_z = len(z_arcs)
    # Add M_pad dummy arcs (s -> t) with huge positive cost (never enter!) so sqrt(m_tot) > m_z + n
    # Make it a SIMPLE graph (no parallel arcs!) by adding dummy nodes w_1..w_d with (s->w_i->t) high cost
    # Wait: even simpler, add D dummy nodes forming a clique/bipartite high-cost gadget with 0 flow!
    # Need m_tot >= (m_z + n)^2 => dummy edges needed ~ (m_z + n)^2.
    # For k=4..8, m_z = 21..73, keep pad moderate for k=4..8: pad = (m_z + n)^2!
    target_m = (m_z + n + 5) ** 2
    need = max(0, target_m - m_z)
    # Build a simple bipartite dummy gadget of size d x d with d = ceil(sqrt(need))
    d = int(math.ceil(math.sqrt(need)))
    n_tot = n + 2 * d
    arcs = list(z_arcs)
    huge_c = 1e7
    added = 0
    for i in range(d):
        for j in range(d):
            if added >= need:
                break
            arcs.append((n + i, n + d + j, 1.0, huge_c))
            added += 1
        if added >= need:
            break
    sup_tot = list(supplies) + [0.0] * (2 * d)
    return n_tot, arcs, sup_tot


def build_zadeh_simple_rand_attack(k, q_bias=1):
    """
    HOSTILE RED-TEAM ADVERSARY #3 attacking R3a:RandE & R3b:RandSq!
    In Zadeh(k), duplicate the crucial low-cost arcs (x_j, y_i) via q_bias length-2 simple paths
    (x_j -> w -> y_i) with slightly staggered costs, OR test plain Zadeh(k) up to k = 14!
    """
    n_base, base_arcs, base_sup = build_zadeh_bad_network(k)
    if q_bias <= 1:
        return n_base, base_arcs, base_sup
    # Subdivide each interior arc (x_j, y_i) into q_bias simple length-2 paths with tiny cost offsets?
    # Better: keep Zadeh exact, add q_bias copies of the (s, x_j) arcs as simple 2-hop paths
    # so random selection hits the active Zadeh arcs more frequently!
    arcs = []
    next_v = n_base
    for u, v, cap, c in base_arcs:
        if u >= 2 and v >= 2:
            # Replace (u, v) with q_bias simple 2-hop paths of same cost & cap
            for _ in range(q_bias):
                w = next_v
                next_v += 1
                arcs.append((u, w, cap, c))
                arcs.append((w, v, cap, 0.0))
        else:
            arcs.append((u, v, cap, c))
    sup = list(base_sup) + [0.0] * (next_v - n_base)
    return next_v, arcs, sup


# =============================================================================
# Experiment Runners
# =============================================================================

def run_pricing_and_highflow_suite():
    print("=" * 126)
    print("PART II-REDTEAM A: HIGH-FLOW 3D FACE-GRID & MIN-WEIGHT BIPARTITE MATCHING — PIVOTS/m & PRICING-SCANS/m")
    print("=" * 126)

    rules = [
        ("R0_cyclic", "R0:Cyclic"),
        ("R2_block", "R2:Block"),
        ("R3a_random_edge", "R3a:RandE"),
        ("R3b_random_sqrt", "R3b:RandSq"),
        ("R5_min_ratio", "R5:MinRat"),
        ("R6_capscale", "R6:CapScl"),
    ]

    families = [
        ("3D_FaceGrid_MaxFlow", [
            ("3DFace_MF(L=3)", build_3d_face_grid_mcf(3, with_costs=False)),
            ("3DFace_MF(L=4)", build_3d_face_grid_mcf(4, with_costs=False)),
            ("3DFace_MF(L=5)", build_3d_face_grid_mcf(5, with_costs=False)),
            ("3DFace_MF(L=6)", build_3d_face_grid_mcf(6, with_costs=False)),
        ]),
        ("3D_FaceGrid_MinCost", [
            ("3DFace_MC(L=3)", build_3d_face_grid_mcf(3, with_costs=True)),
            ("3DFace_MC(L=4)", build_3d_face_grid_mcf(4, with_costs=True)),
            ("3DFace_MC(L=5)", build_3d_face_grid_mcf(5, with_costs=True)),
            ("3DFace_MC(L=6)", build_3d_face_grid_mcf(6, with_costs=True)),
        ]),
        ("MinWeight_SparseBip", [
            ("MW_Bip(n=30)", build_mincost_sparse_bipartite(30, deg=6)),
            ("MW_Bip(n=60)", build_mincost_sparse_bipartite(60, deg=6)),
            ("MW_Bip(n=120)", build_mincost_sparse_bipartite(120, deg=6)),
            ("MW_Bip(n=240)", build_mincost_sparse_bipartite(240, deg=6)),
        ]),
    ]

    for fam_name, instances in families:
        print(f"\n>>> FAMILY: {fam_name}")
        hdr = f"{'Instance':<16} {'n':>4} {'m':>5} | " + " ".join(f"{lbl:>15}" for _, lbl in rules)
        print(hdr + "  [piv/m ; scans/m]")
        print("-" * (len(hdr) + 18))

        ns = []
        piv_m = {rk: [] for rk, _ in rules}
        scn_m = {rk: [] for rk, _ in rules}

        for name, (n, arcs, supplies) in instances:
            m = len(arcs)
            opt_c, _ = highs_min_cost_flow(n, arcs, supplies)
            ns.append(n)
            cells = []
            for rk, _ in rules:
                if rk == "R6_capscale":
                    r = solve_r6_instrumented(n, arcs, supplies, inner_rule="R0_cyclic", seed=42)
                else:
                    s = InstrumentedSimplex(n, arcs, supplies)
                    r = s.solve_instrumented(rule=rk, seed=42)
                assert r["converged"] and abs(r["cost"] - opt_c) < 1e-4 * max(1.0, abs(opt_c)), \
                    f"Err on {name} {rk}: {r['cost']} vs {opt_c}"
                pm = r["pivots"] / m
                sm = r["scans"] / m
                piv_m[rk].append(pm)
                scn_m[rk].append(sm)
                cells.append(f"{pm:>4.1f}m;{sm:>6.1f}m")
            print(f"{name:<16} {n:>4} {m:>5} | " + " ".join(f"{c:>15}" for c in cells))

        # Exponents for Pivots/m and Scans/m!
        exp_p = []
        exp_s = []
        for rk, _ in rules:
            ap = float(np.polyfit(np.log(ns), np.log(piv_m[rk]), 1)[0])
            as_ = float(np.polyfit(np.log(ns), np.log(scn_m[rk]), 1)[0])
            exp_p.append(f"piv~m*n^{ap:>+5.2f}  ")
            exp_s.append(f"scn~m*n^{as_:>+5.2f}  ")
        print(f"{'  Pivots scaling':<28} | " + " ".join(f"{c:>15}" for c in exp_p))
        print(f"{'  Pricing scans':<28} | " + " ".join(f"{c:>15}" for c in exp_s))


def run_hostile_zadeh_redteam():
    print("\n" + "=" * 120)
    print("PART II-REDTEAM B: ASYMPTOTIC ZADEH (k=6..14) + TARGETED KILLERS FOR R2:Block, R5:MinRat, R0:Cyclic, R3:Rand")
    print("=" * 120)

    # 1. Larger Zadeh(k = 6, 8, 10, 12, 14) on all non-Dantzig survivors (average over 5 seeds for R3!)
    print("\n[B1] Asymptotic Zadeh(k = 6, 8, 10, 12, 14) on Non-Dantzig Survivors:")
    print(f"{'k':>3} {'n':>3} {'m':>4} {'2^(k-1)':>8} | {'R0:Cyclic':>10} {'R2:Block':>10} {'R3a:RandE':>11} {'R3b:RandSq':>11} {'R5:MinRat':>10} {'R6:CapScl':>10}")
    print("-" * 92)
    for k in [6, 8, 10, 12, 14]:
        n, arcs, supplies = build_zadeh_bad_network(k)
        m = len(arcs)
        opt_c, _ = highs_min_cost_flow(n, arcs, supplies)
        out = {}
        for rk in ["R0_cyclic", "R2_block", "R5_min_ratio"]:
            s = InstrumentedSimplex(n, arcs, supplies)
            r = s.solve_instrumented(rk, seed=42)
            assert r["converged"] and abs(r["cost"] - opt_c) < 1e-4 * max(1.0, abs(opt_c))
            out[rk] = r["pivots"]
        for rk in ["R3a_random_edge", "R3b_random_sqrt"]:
            vals = []
            for sd in range(5):
                s = InstrumentedSimplex(n, arcs, supplies)
                r = s.solve_instrumented(rk, seed=100 + sd)
                assert r["converged"] and abs(r["cost"] - opt_c) < 1e-4 * max(1.0, abs(opt_c))
                vals.append(r["pivots"])
            out[rk] = float(np.mean(vals))
        r6 = solve_r6_instrumented(n, arcs, supplies, inner_rule="R0_cyclic", seed=42)
        assert abs(r6["cost"] - opt_c) < 1e-4 * max(1.0, abs(opt_c))
        out["R6_capscale"] = r6["pivots"]
        print(f"{k:>3} {n:>3} {m:>4} {1<<(k-1):>8d} | {out['R0_cyclic']:>10d} {out['R2_block']:>10d} "
              f"{out['R3a_random_edge']:>11.1f} {out['R3b_random_sqrt']:>11.1f} {out['R5_min_ratio']:>10d} {out['R6_capscale']:>10d}")

    # 2. Targeted Killer for R2:Block (Zadeh_Block_Killer)
    print("\n[B2] HOSTILE KILLER FOR R2:Block (Cunningham/LEMON Block-Pricing) — Active Zadeh inside 1 Block:")
    print(f"{'k':>3} {'n_tot':>6} {'m_tot':>6} {'B=sqrt(m)':>9} | {'R1:Dantzig':>11} {'R2:Block':>11} {'R0:Cyclic':>11} {'R3a:RandE':>11} {'R6:CapScl':>11}")
    print("-" * 88)
    for k in [4, 5, 6, 7, 8]:
        n, arcs, supplies = build_zadeh_block_killer(k)
        m = len(arcs)
        opt_c, _ = highs_min_cost_flow(n, arcs, supplies)
        B = int(math.ceil(math.sqrt(m + n)))
        res = {}
        for rk in ["R1_dantzig", "R2_block", "R0_cyclic", "R3a_random_edge"]:
            s = InstrumentedSimplex(n, arcs, supplies)
            r = s.solve_instrumented(rk, seed=42)
            assert r["converged"] and abs(r["cost"] - opt_c) < 1e-4 * max(1.0, abs(opt_c))
            res[rk] = r["pivots"]
        r6 = solve_r6_instrumented(n, arcs, supplies, inner_rule="R0_cyclic", seed=42)
        assert abs(r6["cost"] - opt_c) < 1e-4 * max(1.0, abs(opt_c))
        res["R6_capscale"] = r6["pivots"]
        print(f"{k:>3} {n:>6} {m:>6} {B:>9} | {res['R1_dantzig']:>11d} {res['R2_block']:>11d} "
              f"{res['R0_cyclic']:>11d} {res['R3a_random_edge']:>11d} {res['R6_capscale']:>11d}")

    # 3. Targeted Killer for R5:MinRat (Equalized-Cycle-Length Pure-Circulation Zadeh)
    print("\n[B3] HOSTILE KILLER FOR R5:MinRat (c^pi / |C(T, e)|) — Equalized-Cycle-Length Circulation Zadeh:")
    print(f"{'k':>3} {'n':>4} {'m':>5} {'2^(k-1)':>8} | {'R1:Dantzig':>11} {'R5:MinRat':>11} {'R5 nondeg':>10} {'R2:Block':>10} {'R3a:RandE':>10}")
    print("-" * 84)
    for k in [4, 5, 6, 7, 8, 9]:
        n, arcs, supplies = build_zadeh_minrat_killer(k)
        m = len(arcs)
        opt_c, _ = highs_min_cost_flow(n, arcs, supplies)
        res = {}
        for rk in ["R1_dantzig", "R5_min_ratio", "R2_block", "R3a_random_edge"]:
            s = InstrumentedSimplex(n, arcs, supplies)
            r = s.solve_instrumented(rk, seed=42)
            assert r["converged"] and abs(r["cost"] - opt_c) < 1e-4 * max(1.0, abs(opt_c))
            res[rk] = r
        print(f"{k:>3} {n:>4} {m:>5} {1<<(k-1):>8d} | {res['R1_dantzig']['pivots']:>11d} "
              f"{res['R5_min_ratio']['pivots']:>11d} {res['R5_min_ratio']['nondeg']:>10d} "
              f"{res['R2_block']['pivots']:>10d} {res['R3a_random_edge']['pivots']:>10d}")


if __name__ == "__main__":
    run_pricing_and_highflow_suite()
    run_hostile_zadeh_redteam()
