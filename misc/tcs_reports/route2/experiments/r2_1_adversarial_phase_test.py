"""
Route 2 Stage R2-1 Targeted Adversarial Stress Test:
1. Scaling of M3B_PhaseBlock & M3C_Guard on Serial-Diamond up to W=D=160 (m=51,200).
2. Adversarial Pre-Saturated Poisoning Gadget (`B3_poison_ladder`) attacking M3B_PhaseBlock:
   Forces heavy prefixes A_j to land in (0.5, 0.99) via direct drain edges (a_j -> t)
   BEFORE entering funnel u*, testing if M3B_PhaseBlock degrades to Omega(F) phases!
3. Adversarial Reason-3 Slack-Chain Gadget (`B3_reason3_chain`) attacking M3C_Guard:
   Chains vertices where pref ~ 1.99 * dist_s[v_i] hits a slightly slack edge, forcing
   Reason 3 to prune optimal suffixes prematurely!
"""

from __future__ import annotations
from typing import List, Tuple
from benchmarks import DiGraph, make_B3_hard_serial_diamond
from r2_1_mtpo_diagnostics import run_mech3b_phase_blocking_mwu, print_header, print_row
from r2_1_redteam_m3b import run_mech3c_doubling_scale_phase_block


def make_B3_poison_ladder(F: int) -> DiGraph:
    """
    Explicitly engineered to poison M3B_PhaseBlock's ptr[u*] once per phase!
    Wait: in Phase j, we want a heavy prefix A_j to reach u* with weight ~ 0.85..0.95,
    push through ONE light suffix Q_j (weight ~ 0.05..0.15), and then poison ptr[u*]
    against ALL remaining suffixes Q_{j+1}..Q_{F-1} (which have weight ~ 0.16..0.40)!
    How to get A_j to weight ~ 0.90 naturally from delta = 1/(2*alpha*m)?
      - Give A_j a path of length L_A = 8 edges from s -> a_j, plus 1 drain edge (a_j -> t)
        placed FIRST in out_adj[a_j], plus (a_j -> u*) placed SECOND.
      - Wait: doubling (s -> ... -> a_j -> t) stops when 8*w + w > 1 => 9*w > 1 => w in (1/9, 2/9],
        so weight of A_j = 8*w is AUTOMATICALLY in (8/9, 16/9] -> if 8*w > 1 it's dead;
        if we make drain path of length 4 edges (a_j -> d1 -> d2 -> d3 -> t) and A_j of length 5 edges,
        then doubling stops when (5 + 4)*w > 1 => w in (1/9, 2/9], so 5*w in (5/9, 10/9]!
        With 50% probability (depending on log2(m)) 5*w lands strictly in (0.55, 0.99)!
      - Use a cascade of F hubs u_0 -> u_1 -> ... -> u_{F-1} or single hub u* with F heavy
        prefixes A_0..A_{F-1} having slightly varying lengths 5, 6, 7, ..., plus F light prefixes
        B_0..B_{F-1} of length 1 (s -> u*) placed AFTER all A_j in out_adj[s]!
    """
    s, t = 0, 1
    u_star = 2
    vid = 3
    edges: List[Tuple[int, int]] = []

    def add_chain(u: int, v: int, hops: int) -> int:
        nonlocal vid
        prev = u
        for _ in range(hops - 1):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        edges.append((prev, v))
        return prev

    # Put F heavy pre-draining prefixes A_0..A_{F-1} FIRST in out_adj[s]!
    # Each A_j has chain of length 7 from s to a_j, drain chain of length 3 from a_j to t
    # (so when (7+3)*w > 1, 7*w is in (0.7, 1.4] -> specifically tune drain length to 4 so
    # 7/(7+4) = 0.636..1.27, or 5/(5+3) = 0.625..1.25; include multiple ratios 5/9, 6/9, 7/9, 8/9!)
    for j in range(F):
        L_pre = 6 + (j % 4)   # 6, 7, 8, 9
        L_drn = 4             # drain length 4 => pre/(pre+drn) in [0.60, 0.69] -> after last doubling lands in [0.60, 0.99] or >1
        a_j = vid; vid += 1
        prev = s
        for _ in range(L_pre - 1):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        edges.append((prev, a_j))
        # Drain FIRST in out_adj[a_j]
        add_chain(a_j, t, L_drn)
        # Entry to u* SECOND in out_adj[a_j]
        edges.append((a_j, u_star))

    # Put F light prefixes B_0..B_{F-1} AFTER all A_j in out_adj[s]!
    for _ in range(F):
        add_chain(s, u_star, 2)

    # Suffixes Q_0..Q_{F-1} from u* to t of varying lengths (some light, many medium!)
    # Put shortest FIRST so A_j pushes 1 short Q_j and then scans & poisons longer Q_i!
    for i in range(F):
        L_q = 2 + i * 2
        add_chain(u_star, t, L_q)

    return DiGraph(name=f"B3_poison_ladder(F={F})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def make_B3_reason3_chain(F: int) -> DiGraph:
    """
    Adversarial DAG targeting M3C_Guard's Reason-3 (`npref <= 2 * dist_s[v]`):
    Builds F parallel hubs u_0..u_{F-1}; each u_i has a heavy entry A_i of length ~1.8x
    the light entry B_i (so A_i passes `<= 2*dist_s[u_i]`!) placed FIRST in out_adj[s],
    followed by a 2-hop edge u_i -> w_i with slight slack so A_i triggers Reason-3 on
    the outgoing edges of u_i and advances ptr[u_i] permanently before B_i arrives!
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []

    def add_chain(u: int, v: int, hops: int):
        nonlocal vid
        prev = u
        for _ in range(hops - 1):
            nxt = vid; vid += 1
            edges.append((prev, nxt))
            prev = nxt
        edges.append((prev, v))

    u_star = vid; vid += 1
    # Heavy prefix A of length 19 (placed FIRST), light prefix B of length 10 (placed SECOND)
    # 19 <= 2 * 10 = 20, so A enters u_star!
    # Also attach F parallel light prefixes of length 10 to u_star
    add_chain(s, u_star, 19)
    for _ in range(F):
        add_chain(s, u_star, 10)

    # From u_star, connect to F nodes w_0..w_{F-1} via edges of length 2 (so A reaches w_i at 21 > 2*10=20?
    # To make dist_s[w_i] = 10 while u_star -> w_i has length 2, give each w_i a direct path from s of length 10
    # that is blocked later, OR make dist_s[w_i] = 11 via a 1-hop edge from a sister node!)
    # Even simpler: give s -> w_i a 10-hop path AFTER u_star (so dist_s[w_i] = 10, while A->u_star->w_i has 19+2 = 21 > 2*10!)
    # Wait: if s -> w_i has 10 hops, then s can reach w_i directly without u_star!
    # Instead, make u_star -> w_i have length 3 (so dist_s[w_i] = 10 + 3? No, 19+3 = 22 <= 2*13 = 26).
    # Reason 3 ONLY fires when u_star -> w_i has positive slack: dist_s[u_star] + len(u_star, w_i) > dist_s[w_i]!
    # So give w_i a 1-edge bottleneck shortcut from s of length 10 (capacity 1, shared across ALL w_i via a hub h!),
    # while F parallel paths go s --(10)--> u_star --(2)--> w_i --(5)--> t!
    # Let's build THAT exact gadget!
    h_short = vid; vid += 1
    add_chain(s, h_short, 9)  # dist_s[h_short] = 9 (ONLY capacity 1!)
    w_nodes = [vid + i for i in range(F)]
    vid += F
    for i in range(F):
        # Single-capacity shortcut makes dist_s[w_i] = 10!
        edges.append((h_short, w_nodes[i]))
        # Real F-capacity paths go through u_star (dist_s[u_star]=10) -> w_i (2 hops) -> t (5 hops):
        # With heavy A (19 hops) entering u_star FIRST: 19 + 2 = 21 > 2 * dist_s[w_i] = 20 => REASON 3 FIRES
        # on ALL F outgoing edges of u_star, killing u_star for the ENTIRE phase!!
        add_chain(u_star, w_nodes[i], 2)
        add_chain(w_nodes[i], t, 5)

    return DiGraph(name=f"B3_reason3_chain(F={F})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def main():
    print("=" * 124)
    print("TEST 1: Serial-Diamond Scaling up to W=D=160 (m=51,200) — M3B vs M3C")
    print("=" * 124)
    print_header()
    for s in [20, 40, 80, 160]:
        G = make_B3_hard_serial_diamond(W=s, D=s)
        print_row(run_mech3b_phase_blocking_mwu(G, alpha=2.0))
        rm_c, ph_c, r3 = run_mech3c_doubling_scale_phase_block(G, alpha=4.0)
        print_row(rm_c)
        print(f"    -> M3C phases={ph_c}, reason3_fires={r3}")
        print("-" * 124)

    print()
    print("=" * 124)
    print("TEST 2: Adversarial Pre-Saturated Poison Ladder (B3_poison_ladder) vs M3B & M3C")
    print("=" * 124)
    print_header()
    for F in [10, 20, 40, 80]:
        G = make_B3_poison_ladder(F)
        print_row(run_mech3b_phase_blocking_mwu(G, alpha=2.0))
        rm_c, ph_c, r3 = run_mech3c_doubling_scale_phase_block(G, alpha=4.0)
        print_row(rm_c)
        print("-" * 124)

    print()
    print("=" * 124)
    print("TEST 3: Adversarial Reason-3 Slack-Chain (B3_reason3_chain) vs M3B & M3C")
    print("=" * 124)
    print_header()
    for F in [10, 20, 40, 80]:
        G = make_B3_reason3_chain(F)
        print_row(run_mech3b_phase_blocking_mwu(G, alpha=2.0))
        rm_c, ph_c, r3 = run_mech3c_doubling_scale_phase_block(G, alpha=4.0)
        print_row(rm_c)
        print(f"    -> M3C phases={ph_c}, reason3_fires={r3}")
        print("-" * 124)


if __name__ == "__main__":
    main()
