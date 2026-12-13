#!/usr/bin/env bash
set -euo pipefail
source /mnt/raid0/Jirong/icml/lean_accel/env.sh
cd /mnt/raid0/Jirong/icml/lean_accel/bench

DIR="/mnt/raid0/Jirong/icml/TCS_Network/route2/lean_proofs"

echo "=== 1. Checking zero sorry / axiom declarations (Route 2) ==="
if grep -rnE '\b(sorry|admit|axiom)\b' "$DIR"/*.lean; then
  echo "FAIL: found sorry/admit/axiom!"
  exit 1
else
  echo "PASS: zero sorry/admit/axiom occurrences across all Route 2 .lean files."
fi

echo "=== 2. Full Lean 4.15.0 + Mathlib type-checking (Route 2) ==="
for f in R2_0_MTPO_Reduction.lean R2_1_Wavefront_And_Poison_Barriers.lean R2_2_Fractional_MWU_And_GraphStarvation.lean R2_3_Track2B_2D_And_ExactStarvation.lean R2_4_ShiftedBox_And_IRLS_Barriers.lean; do
  echo -n "Checking $f ... "
  lake env lean "$DIR/$f"
  echo "OK"
done

echo "=== 3. Printing exact axiom dependencies for all Route 2 theorems ==="
python3 - << 'PY'
from pathlib import Path
import subprocess

dir_p = Path("/mnt/raid0/Jirong/icml/TCS_Network/route2/lean_proofs")
files = [
    ("R2_0_MTPO_Reduction.lean", [
        "TCSNetwork.Route2.R2_0.mtpo_lemma1_edge_usage_bound",
        "TCSNetwork.Route2.R2_0.mtpo_lemma2_flow_lower_bound",
        "TCSNetwork.Route2.R2_0.mtpo_lemma3_capacity_and_ratio",
        "TCSNetwork.Route2.R2_0.mtpo_lemma4_edge_crossing_bound",
        "TCSNetwork.Route2.R2_0.mtpo_lemma4_cut_sweep_existence",
        "TCSNetwork.Route2.R2_0.residual_floor_convergence_step",
        "TCSNetwork.Route2.R2_0.single_hop_label_bucket_barrier",
    ]),
    ("R2_1_Wavefront_And_Poison_Barriers.lean", [
        "TCSNetwork.Route2.R2_1.budget_bucket_hop_decay_barrier",
        "TCSNetwork.Route2.R2_1.m3c_reason2_no_compounding",
        "TCSNetwork.Route2.R2_1.serial_block_starvation_lower_bound",
        "TCSNetwork.Route2.R2_1.m4_last_clip_edge_saturation",
    ]),
    ("R2_2_Fractional_MWU_And_GraphStarvation.lean", [
        "TCSNetwork.Route2.R2_2.two_rpow_sub_one_le_self",
        "TCSNetwork.Route2.R2_2.fractional_mwu_weight_increment",
        "TCSNetwork.Route2.R2_2.fractional_mwu_edge_congestion",
        "TCSNetwork.Route2.R2_2.graph_block_progress_to_rounds",
    ]),
    ("R2_3_Track2B_2D_And_ExactStarvation.lean", [
        "TCSNetwork.Route2.R2_3.corridor_ratio_violation_witness",
        "TCSNetwork.Route2.R2_3.m4_wave_serial_exp_leak_end_to_end",
        "TCSNetwork.Route2.R2_3.track2b_cut_matching_circularity",
        "TCSNetwork.Route2.R2_3.track2d_unpreconditioned_fom_lower_bound",
    ]),
    ("R2_4_ShiftedBox_And_IRLS_Barriers.lean", [
        "TCSNetwork.Route2.R2_4.shifted_box_high_accuracy_required",
        "TCSNetwork.Route2.R2_4.directed_lp_coarse_feasibility_sufficiency",
        "TCSNetwork.Route2.R2_4.irls_akps_energy_step_tradeoff",
    ]),
]
for fname, thms in files:
    src = (dir_p / fname).read_text()
    tail = "\n" + "\n".join(f"#print axioms {t}" for t in thms) + "\n"
    res = subprocess.run(
        ["lake", "env", "lean", "--stdin"],
        input=src + tail,
        text=True,
        capture_output=True,
        check=True,
    )
    print(f"--- {fname} ---")
    print(res.stdout.strip())
PY
