#!/usr/bin/env bash
set -euo pipefail

# Live terminal monitor for the per-sample TF atlas pipeline.
# Shows a spinner + run status + number of local processed files.
#
# Usage:
#   bash scripts/monitor_tf_atlas_full_per_sample.sh
#   bash scripts/monitor_tf_atlas_full_per_sample.sh --pid-file results/tf_atlas/logs/pipeline_master_YYYY-mm-dd_HHMMSS.pid

PID_FILE=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --pid-file)
      PID_FILE="$2"; shift 2 ;;
    *)
      echo "Unknown arg: $1" >&2
      exit 2
      ;;
  esac
 done

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
LOG_ROOT="$ROOT_DIR/results/tf_atlas/logs"
LOCAL_PROC_DIR="$ROOT_DIR/results/tf_atlas/processed/per_sample"

if [[ -z "$PID_FILE" ]]; then
  PID_FILE="$(ls -1t "$LOG_ROOT"/pipeline_master_*.pid 2>/dev/null | head -n 1 || true)"
fi

if [[ -z "$PID_FILE" ]]; then
  PID_FILE="$(ls -1t "$LOG_ROOT"/full_per_sample_master_*.pid 2>/dev/null | head -n 1 || true)"
fi

if [[ -n "$PID_FILE" && -f "$PID_FILE" ]]; then
  LOG_FILE="${PID_FILE%.pid}.log"
  PID="$(cat "$PID_FILE" || true)"
else
  LOG_FILE="$(ls -1t "$LOG_ROOT"/pipeline_master_*.log "$LOG_ROOT"/full_per_sample_master_*.log 2>/dev/null | head -n 1 || true)"
  PID=""
fi

if [[ -z "$LOG_FILE" ]]; then
  echo "No log file found. Start the run first." >&2
  exit 1
fi

spinner='|/-\\'
idx=0

cleanup() {
  tput cnorm 2>/dev/null || true
  printf '\n'
}
trap cleanup EXIT

tput civis 2>/dev/null || true

echo "Monitoring PID=${PID:-<auto-detect>}"
echo "pid_file=${PID_FILE:-<none>}"
echo "log_file=$LOG_FILE"
echo "local_processed_dir=$LOCAL_PROC_DIR"

echo

while true; do
  idx=$(( (idx + 1) % 4 ))
  spin_char="${spinner:$idx:1}"

  running="no"
  if [[ -n "$PID" ]] && ps -p "$PID" >/dev/null 2>&1; then
    running="yes"
  elif ps -eo cmd | grep -v grep | grep -q "scripts/run_tf_atlas_full_per_sample_nohup.sh"; then
    running="yes"
  fi

  completed="?"
  if [[ -d "$LOCAL_PROC_DIR" ]]; then
    completed="$(find "$LOCAL_PROC_DIR" -maxdepth 1 -type f -name '*_processed.h5ad' 2>/dev/null | wc -l | tr -d ' ')"
  fi

  current="(no log yet)"
  if [[ -f "$LOG_FILE" ]]; then
    current="$(tail -n 1 "$LOG_FILE" | tr -d '\r')"
  fi

  printf "\r[%s] running=%s completed=%s  %s" "$spin_char" "$running" "$completed" "$current"

  if [[ "$running" != "yes" ]]; then
    break
  fi

  sleep 1
 done

printf "\n[done] PID %s is not running\n" "$PID"
if [[ -d "$LOCAL_PROC_DIR" ]]; then
  echo "final_processed_count=$(find "$LOCAL_PROC_DIR" -maxdepth 1 -type f -name '*_processed.h5ad' 2>/dev/null | wc -l | tr -d ' ')"
fi
