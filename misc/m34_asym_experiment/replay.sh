#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
run=$(mktemp -d)
python3 -BS test_m34.py | tee "$run/tests.txt"
diff -u tests.txt "$run/tests.txt"
python3 -BS families.py | tee "$run/families.txt"
diff -u families.txt "$run/families.txt"
python3 -BS ladder.py | tee "$run/ladder.txt"
diff -u ladder.txt "$run/ladder.txt"
for suite in stress parallel; do
  python3 -BS "$suite.py" | tee "$run/$suite.txt"
  diff -u "$suite.txt" "$run/$suite.txt"
done
if [[ ${1:-} == --lean ]]; then
  src="$PWD/Threshold.lean"
  bench="${BENCH:-$PWD/../../lean_accel/bench}"
  if [[ -f "$bench/../env.sh" ]]; then source "$bench/../env.sh"; fi
  cd "$bench"
  { cat "$src"; for name in chord witness extract clean accept logRecord recordStep split; do
      echo "#print axioms M34Trial.$name"
    done; } | lake env lean -j2 --stdin | tee "$run/lean.txt"
  if grep -Eq 'warning:|sorryAx|error:' "$run/lean.txt"; then exit 1; fi
  test "$(grep -c "^'M34Trial\." "$run/lean.txt")" = 8
fi
echo "OK. Replay files in $run"
