#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"

TMPDIR_VER="$(mktemp -d)"
TMP_VER_JSON="$PWD/.verify_tmp_verification.json"
trap 'rm -rf "$TMPDIR_VER" "$TMP_VER_JSON"' EXIT

echo "[1/3] Re-verifying exact cyclotomic strategies, classical grids, and all 19 rational NPA sum-of-squares certificates (about 5 minutes on one core)..."
python3 scripts/coloring_game_verify.py --out "$TMP_VER_JSON"
python3 - "$TMP_VER_JSON" << 'PY'
import json, sys
from pathlib import Path

got_path = Path(sys.argv[1])
ref = json.loads(Path("data/coloring_game/verification.json").read_text())
got = json.loads(got_path.read_text())
assert ref == got, "Mismatch in verification.json"
assert got["all_ok"] is True
print(f"[OK] All {len(got['certificates'])} certificates and {len(got['pairs'])} (n, m) strategy/classical checks match committed verification.json.")
PY

echo "[2/3] Re-assembling results.json from verified certificates and strategies..."
cp data/coloring_game/results.json "$TMPDIR_VER/results.ref.json"
python3 scripts/coloring_game_results.py > /dev/null
python3 - "$TMPDIR_VER" << 'PY'
import json, sys
from pathlib import Path

tmp = Path(sys.argv[1])
ref = json.loads((tmp / "results.ref.json").read_text())
got = json.loads(Path("data/coloring_game/results.json").read_text())
assert ref == got, "Mismatch in results.json"
print("[OK] Rebuilt results.json matches committed data/coloring_game/results.json.")
PY

if python3 -c "import pytest" >/dev/null 2>&1; then
  echo "[3/3] Running algebra, mutation, consistency, and hygiene tests (certificates already verified in step 1)..."
  python3 -m pytest -q tests/ -k "not test_certificate_exact"
else
  echo "[3/3] pytest not installed in active python3; core zero-dependency exact verification above already passed."
fi
