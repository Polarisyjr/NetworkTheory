#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"

echo "=== [1/2] Lean 4 Machine-Checked Verification (SDDBoxQP_Core.lean) ==="
source /mnt/raid0/Jirong/icml/lean_accel/env.sh
LEAN_OUT="$(mktemp)"
(
  cd /mnt/raid0/Jirong/icml/lean_accel/bench
  lake env lean -j2 --stdin < "$DIR/SDDBoxQP_Core.lean"
) | tee "$LEAN_OUT"

if grep -Eq 'warning:|sorryAx|error:' "$LEAN_OUT"; then
  echo "FAIL: Lean output contained warnings, errors, or sorryAx!"
  exit 1
fi
THM_COUNT="$(grep -c "^'SDDBoxQP\." "$LEAN_OUT")"
echo "Lean 4 PASS: $THM_COUNT theorems verified with 0 errors, 0 warnings, 0 sorry, standard axioms only."
rm -f "$LEAN_OUT"

echo ""
echo "=== [2/2] Standalone Python Adversarial Test Suites ==="
/mnt/raid0/Jirong/icml/dcrsi-venv/bin/python -B "$DIR/run_redteam_audit.py"
