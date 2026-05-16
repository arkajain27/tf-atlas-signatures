#!/usr/bin/env bash
set -euo pipefail

# Runs a small, robust end-to-end test:
# 1) Build a 2-sample combined h5ad from extracted 10x MTX triples
# 2) Run QC+preprocess on that combined h5ad
#
# This script uses nohup + PID/log files so it keeps running if VS Code crashes.

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VENV_PY="$ROOT/.venv/bin/python"

RAW_EXTRACTED="$ROOT/data/tf_atlas/raw/extracted"
OUT_BASE="$ROOT/results/tf_atlas"

TEST_RAW="$OUT_BASE/intermediate/tf_atlas_raw_test_2samples_inner.h5ad"
TEST_RAW_PER_SAMPLE="$OUT_BASE/intermediate/h5ad_per_sample"

TEST_PROC="$OUT_BASE/processed/tf_atlas_processed_test_2samples.h5ad"
TEST_FIG="$OUT_BASE/figures/test_2samples"

LOGDIR="$OUT_BASE/logs"
mkdir -p "$LOGDIR" "$TEST_RAW_PER_SAMPLE" "$TEST_FIG" "$(dirname "$TEST_PROC")" "$(dirname "$TEST_RAW")"

BUILD_LOG="$LOGDIR/build_test_2samples.log"
BUILD_PID="$LOGDIR/build_test_2samples.pid"
QC_LOG="$LOGDIR/qc_test_2samples.log"
QC_PID="$LOGDIR/qc_test_2samples.pid"

# Clean previous test artifacts (safe)
rm -f "$BUILD_LOG" "$BUILD_PID" "$QC_LOG" "$QC_PID" "$TEST_RAW" "$TEST_PROC"

# 1) Build test h5ad (2 samples)
nohup "$VENV_PY" "$ROOT/scripts/build_tf_atlas_h5ad_from_mtx.py" \
  --input-dir "$RAW_EXTRACTED" \
  --per-sample-outdir "$TEST_RAW_PER_SAMPLE" \
  --combined-output "$TEST_RAW" \
  --join inner \
  --max-samples 2 \
  >"$BUILD_LOG" 2>&1 &
echo $! > "$BUILD_PID"

echo "[started] build pid=$(cat "$BUILD_PID")"
echo "  log=$BUILD_LOG"

# 2) QC step is launched only after build finishes.
#    We do it in a small watcher loop that polls the build PID.
(
  set -euo pipefail
  bp="$(cat "$BUILD_PID")"
  while kill -0 "$bp" 2>/dev/null; do
    sleep 10
  done

  # Fail fast if build didn't create the output.
  if [ ! -f "$TEST_RAW" ]; then
    echo "[error] build finished but output missing: $TEST_RAW" >>"$QC_LOG"
    exit 1
  fi

  nohup "$VENV_PY" "$ROOT/scripts/qc_preprocess.py" \
    --input "$TEST_RAW" \
    --output "$TEST_PROC" \
    --figdir "$TEST_FIG" \
    >"$QC_LOG" 2>&1 &
  echo $! > "$QC_PID"
  echo "[started] qc pid=$(cat "$QC_PID")" >>"$QC_LOG"
) &

echo "[queued] qc will start after build completes"

cat <<EOF

Status commands:
  tail -n 50 "$BUILD_LOG"
  tail -n 50 "$QC_LOG"
  [ -f "$BUILD_PID" ] && ps -p "$(cat "$BUILD_PID")" -o pid,etime,%cpu,%mem,cmd || true
  [ -f "$QC_PID" ] && ps -p "$(cat "$QC_PID")" -o pid,etime,%cpu,%mem,cmd || true

Outputs (when done):
  $TEST_RAW
  $TEST_PROC
  $TEST_FIG/
EOF
