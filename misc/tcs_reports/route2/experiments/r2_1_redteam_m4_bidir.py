"""
Route 2 Stage R2-1 Sprint 2C:
Surgical Red-Team Against M4_BiDirCap_Wave: `B3_cascading_indeg_dilute(F, R, B)`.

Key insight: in `B3_indeg_dilute`, all fake-indegree twigs came from a single `s -> fake[0]`
edge, so M4_BiDir killed it in O(log m) rounds.
Here we chain `fake_r` BEHIND Block r-1 (`grid[r*B - 1][0] -> fake_r`), so:
  - In Round 1, Block 0's `fake_0` dilutes Block 0's true-edge backward capacities by 5^{-B} << 1/F,
    forcing all flow into Block 0's trap T_0 and starving Block 1 (and `fake_1`!) to 5^{-B}.
  - Only AFTER `fake_0` and `T_0` die (~log m rounds) does flow reach Block 1 + `fake_1`,
    which then starves Block 2 + `fake_2` for another ~log m rounds, ..., forcing Omega(R * log m) rounds!
"""

from __future__ import annotations
from typing import List, Tuple
from benchmarks import DiGraph
from r2_1_test_m4_bidircap import run_m4_bidircap_wave_mwu
from r2_1_mtpo_diagnostics import print_header, print_row


def make_B3_cascading_indeg_dilute(F: int, R: int, B: int = 8) -> DiGraph:
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []
    L = R * B

    grid = [[0] * F for _ in range(L)]
    for l in range(L):
        for i in range(F):
            grid[l][i] = vid; vid += 1
    for i in range(F):
        edges.append((s, grid[0][i]))
        edges.append((grid[L - 1][i], t))
    for l in range(L - 1):
        for i in range(F):
            edges.append((grid[l][i], grid[l + 1][i]))

    # R serial capacity-1 trap chains T_0 .. T_{R-1}
    for r in range(R):
        start_l = r * B
        t_nodes = {}
        for l in range(start_l + 1, L):
            t_nodes[l] = vid; vid += 1
        for l in range(start_l + 1, L - 1):
            edges.append((t_nodes[l], t_nodes[l + 1]))
        if L - 1 in t_nodes:
            edges.append((t_nodes[L - 1], t))
        for b in range(B):
            l = start_l + b
            if l + 1 < L:
                for i in range(F):
                    edges.append((grid[l][i], t_nodes[l + 1]))

    # R CASCADED fake-indegree chains:
    # fake_r starts from s (if r==0) or from grid[r*B - 1][0] (if r > 0)!
    # Each fake_r runs for B steps parallel to Block r and fans 4 twigs into every
    # true node grid[start_l + b][i] (for b = 2..B-1), with EXACT matching hop distance!
    for r in range(R):
        start_l = r * B
        f_chain = [vid + b for b in range(B)]
        vid += B
        if r == 0:
            edges.append((s, f_chain[0]))
        else:
            # Connected from END of Block r-1 -> starved whenever Block r-1 is diluted!
            edges.append((grid[start_l - 1][0], f_chain[0]))
        for b in range(B - 1):
            edges.append((f_chain[b], f_chain[b + 1]))
        for b in range(2, B):
            l = start_l + b
            for i in range(F):
                for _ in range(4):
                    tw = vid; vid += 1
                    edges.append((f_chain[b - 2], tw))
                    edges.append((tw, grid[l][i]))

    return DiGraph(name=f"B3_casc_dilute(F={F},R={R},B={B})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def make_B3_sym_nemesis(F: int = 20, R: int = 16, B: int = 8) -> DiGraph:
    """
    Exact symmetric nemesis of M4_BiDir:
    At each Block r (layers sl..sl+B-1):
      - 2 parallel single-merge capacity-1 traps T_r_a, T_r_b fed ONLY at layer sl -> total leak cap = 2/F.
      - Symmetric fake-indegree amplifier fc_r fed by ALL F paths at layer sl+1 through merge node m_r
        (returning cap 1/F << 2/F) and fanning 4 twigs into every grid[sl+b][i] (b=3..B-1).
    Forces Omega(R * log m) rounds on M4_BiDir (verified: R=2->16 => r=26->38->64->85)!
    """
    s, t = 0, 1
    vid = 2
    edges: List[Tuple[int, int]] = []
    L = R * B
    grid = [[0] * F for _ in range(L)]
    for l in range(L):
        for i in range(F):
            grid[l][i] = vid; vid += 1
    for i in range(F):
        edges.append((s, grid[0][i]))
        edges.append((grid[L - 1][i], t))
    for l in range(L - 1):
        for i in range(F):
            edges.append((grid[l][i], grid[l + 1][i]))
    for r in range(R):
        sl = r * B
        for _ in range(2):
            tc = [vid + k for k in range(L - sl - 1)]; vid += len(tc)
            for k in range(len(tc) - 1):
                edges.append((tc[k], tc[k + 1]))
            edges.append((tc[-1], t))
            for i in range(F):
                edges.append((grid[sl][i], tc[0]))
        m_r = vid; vid += 1
        fc = [vid + b for b in range(B)]; vid += B
        for i in range(F):
            edges.append((grid[sl + 1][i], m_r))
        edges.append((m_r, fc[0]))
        for b in range(B - 1):
            edges.append((fc[b], fc[b + 1]))
        for b in range(3, B):
            l = sl + b
            for i in range(F):
                for _ in range(4):
                    tw = vid; vid += 1
                    edges.append((fc[b - 3], tw))
                    edges.append((tw, grid[l][i]))
    return DiGraph(name=f"B3_sym_nemesis(F={F},R={R})", n=vid, s=s, t=t, edges=edges, is_dag=True)


def main():
    print("=" * 124)
    print("SURGICAL RED-TEAM AGAINST M4_BiDir: B3_cascading_indeg_dilute & B3_sym_nemesis (R = 2 -> 16)")
    print("=" * 124)
    print_header()
    for R in [2, 4, 8, 16]:
        print_row(run_m4_bidircap_wave_mwu(make_B3_cascading_indeg_dilute(F=20, R=R, B=8), alpha=2.0, max_rounds=400))
    print("-" * 124)
    for R in [2, 4, 8, 16]:
        print_row(run_m4_bidircap_wave_mwu(make_B3_sym_nemesis(F=20, R=R, B=8), alpha=2.0, max_rounds=400))
    print("-" * 124)


if __name__ == "__main__":
    main()
