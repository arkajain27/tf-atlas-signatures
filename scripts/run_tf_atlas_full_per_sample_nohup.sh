#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VENV_PY="$ROOT_DIR/.venv/bin/python"

INPUT_DIR="$ROOT_DIR/data/tf_atlas/raw/extracted"
LOCAL_RESULTS="$ROOT_DIR/results/tf_atlas"

LOCAL_RAW_DIR="$LOCAL_RESULTS/intermediate/per_sample_raw"
LOCAL_PROC_DIR="$LOCAL_RESULTS/processed/per_sample"
LOCAL_FIG_ROOT="$LOCAL_RESULTS/figures/per_sample"

TS="$(date +%F_%H%M%S)"
LOGDIR="$LOCAL_RESULTS/logs/full_per_sample_$TS"
MASTER_LOG="$LOCAL_RESULTS/logs/pipeline_master_${TS}.log"
MASTER_PID_FILE="$LOCAL_RESULTS/logs/pipeline_master_${TS}.pid"

# Optional Dropbox sync. Set DROPBOX_UCSD_ROOT to enable, or leave empty for local-only.
DROPBOX_UCSD_ROOT="${DROPBOX_UCSD_ROOT:-}"
USE_DROPBOX=false
if [[ -n "$DROPBOX_UCSD_ROOT" && -d "$DROPBOX_UCSD_ROOT" ]]; then
  DROPBOX_RUN_DIR="$DROPBOX_UCSD_ROOT/results/tf_atlas_runs/${TS}_full_per_sample"
  USE_DROPBOX=true
fi

MIN_FREE_GB="${MIN_FREE_GB:-8}"

mkdir -p "$LOCAL_RAW_DIR" "$LOCAL_PROC_DIR" "$LOCAL_FIG_ROOT" "$LOGDIR"
if $USE_DROPBOX; then
  mkdir -p "$DROPBOX_RUN_DIR/processed/per_sample" "$DROPBOX_RUN_DIR/figures/per_sample" "$DROPBOX_RUN_DIR/logs"
fi

copy_file() {
  local src="$1"; local dest_dir="$2"
  mkdir -p "$dest_dir"
  if command -v rsync >/dev/null 2>&1; then
    rsync -a -- "$src" "$dest_dir/"
  else
    cp -R "$src" "$dest_dir/"
  fi
}

copy_dir_contents() {
  local src_dir="$1"; local dest_dir="$2"
  mkdir -p "$dest_dir"
  if command -v rsync >/dev/null 2>&1; then
    rsync -a -- "$src_dir/" "$dest_dir/"
  else
    cp -R "$src_dir/." "$dest_dir/"
  fi
}

move_file() {
  local src="$1"; local dest_dir="$2"
  mkdir -p "$dest_dir"
  mv -f "$src" "$dest_dir/" || {
    copy_file "$src" "$dest_dir"
    rm -f "$src"
  }
}

move_dir() {
  local src_dir="$1"; local dest_dir="$2"
  mkdir -p "$(dirname "$dest_dir")"
  rm -rf "$dest_dir" || true
  mv "$src_dir" "$dest_dir" || {
    mkdir -p "$dest_dir"
    copy_dir_contents "$src_dir" "$dest_dir"
    rm -rf "$src_dir"
  }
}

{
  echo "$$" > "$MASTER_PID_FILE"
  printf '%s\n' "[info] MASTER_PID_FILE=$MASTER_PID_FILE"
  printf '%s\n' "[info] MASTER_LOG=$MASTER_LOG"
} >>"$MASTER_LOG"

printf '%s\n' "[info] ROOT_DIR=$ROOT_DIR" | tee -a "$MASTER_LOG"
printf '%s\n' "[info] INPUT_DIR=$INPUT_DIR" | tee -a "$MASTER_LOG"
printf '%s\n' "[info] LOCAL_RESULTS=$LOCAL_RESULTS" | tee -a "$MASTER_LOG"
printf '%s\n' "[info] USE_DROPBOX=$USE_DROPBOX" | tee -a "$MASTER_LOG"
if $USE_DROPBOX; then
  printf '%s\n' "[info] DROPBOX_RUN_DIR=$DROPBOX_RUN_DIR" | tee -a "$MASTER_LOG"
fi

if [[ ! -x "$VENV_PY" ]]; then
  echo "[error] Python not found/executable: $VENV_PY" >&2
  exit 1
fi

if [[ ! -d "$INPUT_DIR" ]]; then
  echo "[error] Input dir not found: $INPUT_DIR" >&2
  exit 1
fi

# Discover sample prefixes from extracted MTX triples.
PREFIXES=()
while IFS= read -r fpath; do
  fname="$(basename "$fpath")"
  PREFIXES+=("${fname%_matrix.mtx.gz}")
done < <(find "$INPUT_DIR" -maxdepth 1 -type f -name '*_matrix.mtx.gz' | sort)

if [[ ${#PREFIXES[@]} -eq 0 ]]; then
  echo "[error] No samples discovered in $INPUT_DIR" >&2
  exit 1
fi

echo "[discover] samples=${#PREFIXES[@]}" | tee -a "$MASTER_LOG"

for prefix in "${PREFIXES[@]}"; do
  # Skip if already processed locally
  local_out="$LOCAL_PROC_DIR/${prefix}_processed.h5ad"
  if [[ -f "$local_out" ]]; then
    echo "[skip] already exists locally: $local_out"
    continue
  fi

  # Skip if already on Dropbox (when enabled)
  if $USE_DROPBOX; then
    out_on_dropbox="$DROPBOX_RUN_DIR/processed/per_sample/${prefix}_processed.h5ad"
    if [[ -f "$out_on_dropbox" ]]; then
      echo "[skip] already exists on Dropbox: $out_on_dropbox"
      continue
    fi
  fi

  # Check free space on local filesystem before starting this sample.
  avail_kb="$(df -Pk "$ROOT_DIR" | awk 'NR==2{print $4}')"
  free_gb=""
  if [[ "$avail_kb" =~ ^[0-9]+$ ]]; then
    free_gb="$((avail_kb / 1024 / 1024))"
  fi
  if [[ -n "$free_gb" ]] && (( free_gb < MIN_FREE_GB )); then
    echo "[stop] low disk: free=${free_gb}G < MIN_FREE_GB=${MIN_FREE_GB}G (prefix=$prefix)" >&2
    exit 2
  fi

  raw_h5ad="$LOCAL_RAW_DIR/${prefix}.h5ad"
  proc_h5ad="$LOCAL_PROC_DIR/${prefix}_processed.h5ad"
  figdir="$LOCAL_FIG_ROOT/${prefix}"
  sample_log="$LOGDIR/${prefix}.log"

  echo "[sample] $prefix (free=${free_gb:-?}G)" | tee -a "$MASTER_LOG"

  # Build per-sample raw h5ad locally, then QC+preprocess.
  if (
    set -euo pipefail
    echo "[build] $prefix"
    "$VENV_PY" -u "$ROOT_DIR/scripts/build_tf_atlas_h5ad_from_mtx.py" \
      --input-dir "$INPUT_DIR" \
      --per-sample-outdir "$LOCAL_RAW_DIR" \
      --only-prefix "$prefix"

    echo "[qc] $prefix"
    MPLBACKEND=Agg "$VENV_PY" -u "$ROOT_DIR/scripts/qc_preprocess.py" \
      --input "$raw_h5ad" \
      --output "$proc_h5ad" \
      --figdir "$figdir"
  ) >"$sample_log" 2>&1; then
    {
      # Sync to Dropbox if enabled
      if $USE_DROPBOX; then
        echo "[sync] $prefix -> Dropbox"
        copy_file "$proc_h5ad" "$DROPBOX_RUN_DIR/processed/per_sample"
        copy_dir_contents "$figdir" "$DROPBOX_RUN_DIR/figures/per_sample/${prefix}"
        copy_file "$sample_log" "$DROPBOX_RUN_DIR/logs"
      fi

      # Clean up raw intermediate (keep processed + figures locally)
      echo "[cleanup] raw intermediate"
      rm -f "$raw_h5ad"

      echo "[done] $prefix"
    } >>"$sample_log" 2>&1
  else
    echo "[error] sample failed: $prefix (see $sample_log)" >&2
    rm -f "$raw_h5ad" "$proc_h5ad" || true
    rm -rf "$figdir" || true
  fi

  echo "[progress] completed_processed=$(find "$LOCAL_PROC_DIR" -maxdepth 1 -type f -name '*_processed.h5ad' 2>/dev/null | wc -l | tr -d ' ')" | tee -a "$MASTER_LOG"

done

echo "[all-done] Results in $LOCAL_PROC_DIR" | tee -a "$MASTER_LOG"
if $USE_DROPBOX; then
  echo "[all-done] Also synced to $DROPBOX_RUN_DIR" | tee -a "$MASTER_LOG"
fi
