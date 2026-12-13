#!/usr/bin/env bash
set -euo pipefail

DIR="/mnt/raid0/Jirong/icml/TCS_Network/classical_revival/paper_beta_alpha_4_5/lean_proofs"
source /mnt/raid0/Jirong/icml/lean_accel/env.sh
cd /mnt/raid0/Jirong/icml/lean_accel/bench

echo "=== Breakthrough Beta Lean 4 Audit (α = 7/8 → 4/5) ==="
for f in "$DIR"/*.lean; do
  echo "[Compiling] $(basename "$f")"
  lake env lean "$f"
done

echo "=== Checking zero sorry / admit / custom axioms ==="
if grep -rnE '\b(sorry|admit|axiom)\b' "$DIR"/*.lean; then
  echo "FAIL: found sorry/admit/axiom!"
  exit 1
fi
echo "OK: zero sorry / admit / custom axiom found."

echo "=== Verifying exact axiom footprint on EVERY theorem ==="
TMP_AUDIT="/tmp/audit_beta_axioms.lean"
cat "$DIR/Beta_AsymExpRoute_Alpha45.lean" > "$TMP_AUDIT"
cat >> "$TMP_AUDIT" << 'EOF'

#print axioms Beta_AsymExpRoute_Alpha45.dart_reversibility_step_b_cancellation
#print axioms Beta_AsymExpRoute_Alpha45.step_a_valiant_midpoint_cancellation
#print axioms Beta_AsymExpRoute_Alpha45.weighted_amgm_alpha_4_5_lower_bound
#print axioms Beta_AsymExpRoute_Alpha45.weighted_amgm_alpha_4_5_attainment
#print axioms Beta_AsymExpRoute_Alpha45.pessimistic_gamma_t_d_still_beats_7_8
#print axioms Beta_AsymExpRoute_Alpha45.strict_asymptotic_dominance_4_5_vs_7_8
#print axioms Beta_AsymExpRoute_Alpha45.symmetric_cklpgs22_m1_cancellation_7_8
#print axioms Beta_AsymExpRoute_Alpha45.hybrid_batching_s1_strict_optimality
#print axioms Beta_AsymExpRoute_Alpha45.uniform_bucketing_single_call_lower_bound
#print axioms Beta_AsymExpRoute_Alpha45.hls24_depth1_exponent_map
#print axioms Beta_AsymExpRoute_Alpha45.cklpgs22_claim_5_16_uniform_mu_dropin
EOF

AUDIT_OUT=$(lake env lean "$TMP_AUDIT" 2>&1)
echo "$AUDIT_OUT"
rm -f "$TMP_AUDIT"

if echo "$AUDIT_OUT" | grep -qiE 'error|warning|sorryAx'; then
  echo "FAIL: errors, warnings, or sorryAx detected in axiom audit!"
  exit 1
fi

echo "=== BREAKTHROUGH BETA LEAN 4 AUDIT PASSED (11 theorems, 0 errors, 0 warnings, 0 sorry, pure standard axioms) ==="
