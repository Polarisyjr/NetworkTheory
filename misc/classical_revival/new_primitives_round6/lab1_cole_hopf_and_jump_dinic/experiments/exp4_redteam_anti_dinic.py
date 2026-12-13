"""
exp4_redteam_anti_dinic.py — Hostile White-Box Red-Team of Primitive 2 (Anti-Dinic).

Exposes exact worst-case ceilings of ALL Primitive 2 variants:
  A1. BudgetRevivalBomb(k) [100% Unit-Capacity DAG]:
      Dense dead-end cluster H = K_{2k, 2k} (m_H = 4k^2) behind a single unit-cap exit
      w_out -> t (saturated on path 1) fed by k entry chains of decreasing lengths.
      Forces Theta(k) full re-scans of H in ONE phase => Omega(k * m) = Omega(m^{3/2})
      for ExpB-Det and ExpB-LoD!

  A2. DiamondBudgetSlacked(k) [100% Unit-Capacity DAG, full slack B = 8k]:
      Chain of k length-(1 vs 2) diamonds feeding dead-end H = K_{2k, 2k} with full
      budget slack B = 8k (so rem at w_in ranges over all k values [4k, 5k]).
      Tests whether even RANDOMIZED ExpB-Rnd suffers Theta(k * m) or Theta(sqrt(k) * m)
      on a pure acyclic DAG!

  A3. ResidualCycleBomb(k) [100% Unit-Capacity DAG -> Cyclic Residual Graph in Phase 2!]:
      Phase 1 saturates a short path (len 2k+1) through a ladder x_0->y_0->...->x_{k-1}->y_{k-1},
      creating reverse arcs that form k directed 4-cycles in G_res.
      Phase 2 has shortest path len 4k+1 => B = 8k (huge 4k slack!), saturates w_exit -> t
      immediately, and enters the dead cyclic ladder with rem = 5k.
      Because `on_stack` disables `dead_budget` memoization, ALL THREE variants
      (ExpB-Det, ExpB-Rnd, ExpB-LoD) explode EXPONENTIALLY Omega(2^k) in Phase 2,
      while standard Dinic finishes in 2 phases (O(m) total scans)!
"""
import math
from benchmarks import exact_max_flow_nx, verify_dag
from exp2_anti_dinic import (
    run_dinic,
    run_jump_dinic,
    run_bidir_memo_dinic,
    run_exp_bucket_dinic,
)


def _next_pow2(x):
    return 1 << (x - 1).bit_length()


# ---------------------------------------------------------------------------
# Adversary A1: BudgetRevivalBomb(k) — Unit-capacity DAG
# ---------------------------------------------------------------------------
def build_budget_revival_bomb(k):
    """
    Unit-capacity DAG where H = K_{2k, 2k} (m_H = 4k^2) dominates m (~6.5 k^2).
    Shortest path len = 2k + 1 => B = 4k (for k power of 2).
    k entry chains of decreasing lengths (3k-3 .. 2k-2) hit w_in with strictly
    increasing budgets rem = k+3 .. 2k+2, forcing k full re-scans of H in 1 phase!
    """
    edges = []
    s, t = 0, 1
    next_v = 2
    w_in = next_v; next_v += 1
    w_out = next_v; next_v += 1

    def add_chain(a, b, length):
        nonlocal next_v
        prev = a
        for _ in range(length - 1):
            v = next_v; next_v += 1
            edges.append((prev, v, 1.0))
            prev = v
        edges.append((prev, b, 1.0))

    # Path 0 (len 2k + 1): saturates w_out -> t immediately!
    add_chain(s, w_out, 2 * k)
    edges.append((w_out, t, 1.0))

    # k entry chains in DECREASING length order => strictly INCREASING rem at w_in!
    for idx in range(k):
        L_entry = (3 * k - 3) - idx
        add_chain(s, w_in, L_entry)

    # Dense dead-end cluster H = K_{2k, 2k}
    H_sz = 2 * k
    left = [next_v + i for i in range(H_sz)]; next_v += H_sz
    right = [next_v + i for i in range(H_sz)]; next_v += H_sz
    for u in left:
        edges.append((w_in, u, 1.0))
    for u in left:
        for v in right:
            edges.append((u, v, 1.0))
    for v in right:
        edges.append((v, w_out, 1.0))

    # Extra valid path so F* = 2
    add_chain(s, t, 2 * k + 2)
    return next_v, edges, s, t


# ---------------------------------------------------------------------------
# Adversary A2: DiamondBudgetSlacked(k) — Full-slack DAG targeting ExpB-Rnd too!
# ---------------------------------------------------------------------------
def build_diamond_budget_slacked(k):
    """
    Unit-capacity DAG with B = 8k (shortest path = 4k + 1):
      - Path 0: s -> (len 4k) -> w_out -> t (len 4k+1 => B = 8k for k power of 2!).
        Saturates w_out -> t immediately.
      - Entry to w_in: prefix chain s -> p0 (len 4k - k = 3k), followed by k
        length-(1 vs 2) diamonds from p0 to w_in!
        Shortest path through diamonds to w_out -> t has len 3k + k + 4 = 4k + 4 > 4k + 1,
        so dt[s] = 4k + 1 and B = 8k!
        Paths through diamonds reach w_in with ALL lengths in [4k, 5k], so rem at w_in
        spans ALL k values [3k, 4k] — ALWAYS >= dt[w_in] = 3!
      - Dense cluster H = K_{2k, 2k} between w_in and w_out!
    """
    edges = []
    s, t = 0, 1
    next_v = 2
    w_in = next_v; next_v += 1
    w_out = next_v; next_v += 1

    def add_chain(a, b, length):
        nonlocal next_v
        prev = a
        for _ in range(length - 1):
            v = next_v; next_v += 1
            edges.append((prev, v, 1.0))
            prev = v
        edges.append((prev, b, 1.0))

    # Shortest path len = 4k + 1 => B = 8k
    add_chain(s, w_out, 4 * k)
    edges.append((w_out, t, 1.0))

    # Prefix chain s -> d_0 of length 3k + 1
    d_nodes = [next_v + i for i in range(k)] + [w_in]
    next_v += k
    add_chain(s, d_nodes[0], 3 * k + 1)

    # k diamonds: 2-hop branch listed first, 1-hop branch second
    for i in range(k):
        u, v = d_nodes[i], d_nodes[i + 1]
        mid = next_v; next_v += 1
        edges.append((u, mid, 1.0))
        edges.append((mid, v, 1.0))
        edges.append((u, v, 1.0))

    # Dense dead-end cluster H = K_{2k, 2k}
    H_sz = 2 * k
    left = [next_v + i for i in range(H_sz)]; next_v += H_sz
    right = [next_v + i for i in range(H_sz)]; next_v += H_sz
    for u in left:
        edges.append((w_in, u, 1.0))
    for u in left:
        for v in right:
            edges.append((u, v, 1.0))
    for v in right:
        edges.append((v, w_out, 1.0))

    return next_v, edges, s, t


# ---------------------------------------------------------------------------
# Adversary A3: ResidualCycleBomb(k) — Exponential Omega(2^k) on ALL ExpBucket!
# ---------------------------------------------------------------------------
def build_residual_cycle_bomb(k):
    """
    100% unit-capacity DAG (n = O(k), m = O(k), F* = 2) that Dinic solves in 2 phases
    (< 7x m scans), but forces EXPONENTIAL Omega(2^k) DFS backtracking in Phase 2
    for ALL THREE ExpBucket variants (Det, Rand, LowDeg)!

    Construction:
      - Phase 1: Shortest path s -> x_0 -> y_0 -> x_1 -> y_1 -> ... -> x_{k-1} -> y_{k-1} -> t
        has length 2k + 1. Let B1 = next_pow2(2k + 1) <= 4k.
        After Phase 1 saturates this path, G_res contains backward edges:
          y_i -> x_i  and  x_{i+1} -> y_i.
      - Forward chords in original DAG: x_i -> x_{i+1} and y_i -> y_{i+1}.
        Combined with the Phase 1 reverse arcs, (x_i, x_{i+1}, y_i) and
        (x_i, x_{i+1}, y_{i+1}, y_i) form a chain of k overlapping directed cycles in G_res!
      - Phase 2 starts at distance L2 = 2 * B1 + 1 (so Phase 2 is strictly AFTER Phase 1's
        bucket B1, and Phase 2's bucket is B2 = 4 * B1 >= 8k!!):
          * Path 2a (len L2): s -> (len L2 - 1) -> w_exit -> t. Saturates w_exit -> t FIRST!
          * Entry 2b: s -> (len L2 - k) -> x_0, plus y_{k-1} -> w_exit.
            Since shortest path via x_0 to t has length (L2 - k) + (k + 2) = L2 + 2 > L2,
            dt[s] = L2, so B2 = 4 * B1!
            When Phase 2 DFS enters x_0, remaining budget is rem = B2 - (L2 - k) = 2*B1 + k - 1 >= 5k,
            while dt[x_i] <= k + 2!
            Every vertex in the k-cycle ladder has an active edge pointing back to `on_stack`,
            disabling `dead_budget` and triggering EXPONENTIAL Omega(2^k) simple-path search!
    """
    edges = []
    s, t = 0, 1
    next_v = 2
    x = [next_v + i for i in range(k)]; next_v += k
    y = [next_v + i for i in range(k)]; next_v += k

    def add_chain(a, b, length):
        nonlocal next_v
        prev = a
        for _ in range(length - 1):
            v = next_v; next_v += 1
            edges.append((prev, v, 1.0))
            prev = v
        edges.append((prev, b, 1.0))

    # Phase 1 shortest path (len 2k + 1)
    edges.append((s, x[0], 1.0))
    for i in range(k):
        edges.append((x[i], y[i], 1.0))
        if i + 1 < k:
            edges.append((y[i], x[i + 1], 1.0))
    edges.append((y[k - 1], t, 1.0))

    # Forward chords (still a strict DAG: x_0 < y_0 < x_1 < y_1 < ...!)
    for i in range(k - 1):
        edges.append((x[i], x[i + 1], 1.0))
        edges.append((y[i], y[i + 1], 1.0))

    B1 = _next_pow2(2 * k + 1)
    L2 = 2 * B1 + 1  # Strictly > B1, so NEVER entered in Phase 1! Sets B2 = 4 * B1!

    w_exit = next_v; next_v += 1
    edges.append((y[k - 1], w_exit, 1.0))
    edges.append((w_exit, t, 1.0))

    # Path 2a (len L2): saturates w_exit -> t on first augmentation of Phase 2!
    add_chain(s, w_exit, L2 - 1)
    # Entry 2b into cyclic ladder (len L2 - k): enters x_0 with HUGE remaining budget rem >= 5k!
    add_chain(s, x[0], L2 - k)

    return next_v, edges, s, t


def run_redteam():
    print("=== HOSTILE RED-TEAM OF PRIMITIVE 2 (ANTI-DINIC) — Metric: Exact Scans / m [phases] ===")
    tests = []
    for k in [8, 16, 32, 64]:
        tests.append((f"BudgetRevival({k})", build_budget_revival_bomb(k)))
    for k in [4, 8, 16, 32]:
        tests.append((f"DiamondSlack({k})", build_diamond_budget_slacked(k)))
    for k in [4, 6, 8, 10, 12, 14]:
        tests.append((f"ResCycleBomb({k})", build_residual_cycle_bomb(k)))

    header = (
        f"{'Adversary':20s} | {'m':>6s} | {'F*':>3s} | "
        f"{'Dinic':>12s} | {'JumpDinic':>13s} | {'BiDirMemo':>12s} | "
        f"{'ExpB-Det':>15s} | {'ExpB-Rnd':>15s} | {'ExpB-LoD':>15s}"
    )
    print(header)
    print("-" * len(header))

    for name, (n, edges, s, t) in tests:
        assert verify_dag(n, edges) is not None, f"{name} is not a DAG!"
        fstar = exact_max_flow_nx(n, edges, s, t)
        m = len(edges)
        cap_eb = 3_000_000

        r_din = run_dinic(n, edges, s, t, fstar)
        r_jmp = run_jump_dinic(n, edges, s, t, fstar, max_scan_budget=cap_eb)
        r_bid = run_bidir_memo_dinic(n, edges, s, t, fstar)
        r_ed = run_exp_bucket_dinic(n, edges, s, t, fstar, mode="det", max_scan_budget=cap_eb)
        r_er = run_exp_bucket_dinic(n, edges, s, t, fstar, mode="rand", max_scan_budget=cap_eb)
        r_el = run_exp_bucket_dinic(n, edges, s, t, fstar, mode="lowdeg", max_scan_budget=cap_eb)

        def fmt(r, w=12):
            if r.get("aborted"):
                s_val = f">{r['scans_per_m']:.0f}x[{r['phases']}]"
            else:
                s_val = f"{r['scans_per_m']:.1f}x[{r['phases']}]"
            return f"{s_val:>{w}s}"

        print(
            f"{name:20s} | {m:6d} | {fstar:3.0f} | "
            f"{fmt(r_din, 12)} | {fmt(r_jmp, 13)} | {fmt(r_bid, 12)} | "
            f"{fmt(r_ed, 15)} | {fmt(r_er, 15)} | {fmt(r_el, 15)}",
            flush=True,
        )


if __name__ == "__main__":
    run_redteam()
