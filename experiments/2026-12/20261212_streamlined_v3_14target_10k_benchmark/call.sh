#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd -- "$HERE/../../.." && pwd)"
FOUNDRY_PY="${FOUNDRY_PY:-/home/junjiechen/miniforge3/envs/foundry/bin/python}"
MODE="${1:-status}"
shift || true

case "$MODE" in
  status)
    echo "FragStitch root: $ROOT"
    echo "Experiment dir:  $HERE"
    echo "Settings file:   $HERE/settings.json"
    echo "Engine commit:   $(git -C "$ROOT/engine" rev-parse HEAD 2>/dev/null || echo unknown)"
    echo "Shared audit:    $ROOT/benchmark/audit_replay.py"
    echo "New runs root:   $ROOT/runs/2026-12/$(basename "$HERE")"
    ;;
  test-audit)
    PYTHONPATH="$ROOT/engine/src:$ROOT/benchmark" \
      "$FOUNDRY_PY" -m unittest discover -s "$ROOT/benchmark/tests" -p "test_*.py" "$@"
    ;;
  test-engine)
    PYTHONPATH="$ROOT/engine/src" \
      "$FOUNDRY_PY" -m unittest discover -s "$ROOT/engine/tests" -p "test_*.py" "$@"
    ;;
  allcluster)
    "$FOUNDRY_PY" "$HERE/run_allcluster_all28_mpnn_af3.py" "$@"
    ;;
  p0-audit)
    "$FOUNDRY_PY" "$HERE/run_p0_unified_audit.py" "$@"
    ;;
  *)
    echo "Usage: $0 [status|test-audit|test-engine|allcluster|p0-audit]" >&2
    exit 2
    ;;
esac
