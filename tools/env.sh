# Source this once from anywhere:  source tools/env.sh
# Afterwards the commands quoted in the notes (python3 -BS checks/<script>.py) work from inside
# each topic folder, including scripts that import modules kept in another folder's checks/.
_root="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")/.." && pwd)"
PYTHONPATH="$(printf '%s:' "$_root"/*/checks)${PYTHONPATH:-}"
export PYTHONPATH="${PYTHONPATH%:}"
unset _root
