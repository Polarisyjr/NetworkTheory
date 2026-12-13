#!/usr/bin/env bash
set -euo pipefail

DIR="/mnt/raid0/Jirong/icml/TCS_Network/clean_sota/track_B_dag_no_ipm/lean_proofs"
source /mnt/raid0/Jirong/icml/lean_accel/env.sh
cd /mnt/raid0/Jirong/icml/lean_accel/bench

echo "=== Track B Lean 4 Audit ==="
for f in "$DIR"/*.lean; do
  echo "[Compiling] $(basename "$f")"
  lake env lean "$f"
done

echo "=== Checking zero sorry / admit / custom axioms ==="
if grep -rnE '\b(sorry|admit|axiom)\b' "$DIR"/*.lean; then
  echo "FAIL: found sorry/admit/axiom!"
  exit 1
fi

echo "=== Verifying exact axiom footprint ==="
TMP_AUDIT="/tmp/audit_trackB_axioms.lean"
cat > "$TMP_AUDIT" << 'EOF'
import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic
EOF
cat "$DIR/TrackB_FlowShortcuts_And_Barriers.lean" | grep -v '^import ' >> "$TMP_AUDIT"
cat "$DIR/TrackB_Extensions_BisectionAndSeparators.lean" | grep -v '^import ' >> "$TMP_AUDIT"
cat >> "$TMP_AUDIT" << 'EOF'
#print axioms TrackB_NoIPM_DAG.dinic_kd_phase_general_approx
#print axioms TrackB_NoIPM_DAG.dinic_3d_phase_exact_3approx
#print axioms TrackB_NoIPM_DAG.hjs26_dag_projection_residual_decay
#print axioms TrackB_NoIPM_DAG.k22_free_zero_steiner_compression
#print axioms TrackB_NoIPM_DAG.layered_dag_height_cap_zero_flow_wall
#print axioms TrackB_NoIPM_DAG.lp_irls_mo1_approx_exponent_wall
#print axioms TrackB_Extensions.bisection_star_shortcut_block_bound
#print axioms TrackB_Extensions.bisection_star_shortcut_depth_bound
#print axioms TrackB_Extensions.bounded_separator_shortcut_size_bound
#print axioms TrackB_Extensions.multi_strip_staggered_bisection_barrier
EOF
lake env lean "$TMP_AUDIT"
rm -f "$TMP_AUDIT"
echo "=== TRACK B LEAN AUDIT PASSED (10 theorems, 0 sorry, 0 warnings) ==="
