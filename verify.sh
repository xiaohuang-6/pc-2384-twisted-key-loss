#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

# Refuse optimization flags unconditionally (literal exit 2)
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
  echo "ERROR: PYTHONOPTIMIZE must not be set." >&2
  exit 2
fi

PYTHON="${PYTHON:-python3}"

# Verify literal exit 2 refusal under -O and PYTHONOPTIMIZE=1
set +e
"$PYTHON" -O "$ROOT/scripts/common.py" >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 "$PYTHON" "$ROOT/scripts/common.py" >/dev/null 2>&1
RC_ENV=$?
set -e
if [[ "$RC_O" -ne 2 || "$RC_ENV" -ne 2 ]]; then
  echo "ERROR: expected exit 2 refusal (-O=$RC_O, PYTHONOPTIMIZE=1=$RC_ENV)" >&2
  exit 1
fi
echo "OPT_REFUSAL PASS: -O exit=$RC_O, PYTHONOPTIMIZE=1 exit=$RC_ENV"

# Run theorem generators + dynamic primary-source audit
"$PYTHON" -B "$ROOT/scripts/prove_theorem_1.py"
"$PYTHON" -B "$ROOT/scripts/prove_theorem_2.py"
"$PYTHON" -B "$ROOT/scripts/prove_theorem_3.py"
"$PYTHON" -B "$ROOT/scripts/prove_theorem_4.py"
"$PYTHON" -B "$ROOT/scripts/prove_theorem_5.py"
"$PYTHON" -B "$ROOT/scripts/audit_literature.py"

# Independent zero-warning ISO C++17 cross-check (binary placed outside repo)
CC_BIN="$(mktemp "${TMPDIR:-/tmp}/pc2384_cc.XXXXXX")"
trap 'rm -f "$CC_BIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror "$ROOT/cpp/crosscheck.cpp" -o "$CC_BIN"
"$CC_BIN" "$ROOT/data"

# Validate Markdown math/headers/hygiene and SHA-256 manifest
"$PYTHON" -B "$ROOT/scripts/validate_markdown.py"
"$PYTHON" -B "$ROOT/scripts/verify_manifest.py"

# Adversarial 38-test tamper suite
"$PYTHON" -B "$ROOT/scripts/test_tamper.py"

# Final zero-.pyc check
PYC_COUNT="$("$PYTHON" -B -c "from pathlib import Path; r=Path('$ROOT'); print(sum(1 for p in r.rglob('*.pyc') if '.git' not in p.parts))")"
if [[ "$PYC_COUNT" -ne 0 ]]; then
  echo "ERROR: PYC_COUNT=$PYC_COUNT" >&2
  exit 1
fi
echo "VERIFY PASS: all theorems, audit, C++17, markdown/hygiene, manifest, 38/38 tamper, PYC_COUNT=0"
