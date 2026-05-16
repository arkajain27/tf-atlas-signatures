#!/usr/bin/env bash
set -euo pipefail

# Master script for TF Atlas downstream analysis.
# Assumes per-sample QC+preprocessing has already been completed.
#
# Steps:
#   1) Consolidate per-sample processed h5ad files into one combined object
#   2) Run differential expression (each TF vs GFP control)
#   3) Run functional enrichment on DEG results
#
# Usage:
#   bash scripts/run_tf_atlas_downstream.sh
#
# Prerequisites:
#   - .venv with all requirements installed
#   - Per-sample processed h5ad files under results/tf_atlas/processed/per_sample/

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VENV_PY="$ROOT_DIR/.venv/bin/python"

infer_control_label() {
  local combined="$1"
  "$VENV_PY" - "$combined" <<'PY'
import re
import sys
import scanpy as sc

path = sys.argv[1]
adata = sc.read_h5ad(path, backed="r")
labels = set(map(str, adata.obs["sample_id"].unique().tolist()))
conditions = set()
for label in labels:
  m = re.search(r"_([A-Za-z0-9]+)_S\d+$", label)
  if m:
    conditions.add(m.group(1))

if "GFP" in conditions:
  print("GFP")
elif "EB" in conditions:
  print("EB")
else:
  print("")
PY
}

PROCESSED_DIR="$ROOT_DIR/results/tf_atlas/processed/per_sample"
COMBINED_H5AD="$ROOT_DIR/results/tf_atlas/processed/tf_atlas_combined.h5ad"
DEG_DIR="$ROOT_DIR/results/tf_atlas/deg"
ENRICHMENT_DIR="$ROOT_DIR/results/tf_atlas/enrichment"
FIG_DIR="$ROOT_DIR/results/tf_atlas/figures/combined"

if [[ ! -x "$VENV_PY" ]]; then
  echo "[error] Python not found: $VENV_PY" >&2
  echo "Run: python3 -m venv .venv && .venv/bin/pip install -r requirements.txt" >&2
  exit 1
fi

# Count available per-sample files
n_samples=$(find "$PROCESSED_DIR" -name '*_processed.h5ad' 2>/dev/null | wc -l)
if [[ "$n_samples" -eq 0 ]]; then
  echo "[error] No per-sample processed h5ad files found in $PROCESSED_DIR" >&2
  echo "Run the per-sample pipeline first: bash scripts/run_tf_atlas_full_per_sample_nohup.sh" >&2
  exit 1
fi

echo "[info] Found $n_samples per-sample processed files"

# Step 1: Consolidate
if [[ -f "$COMBINED_H5AD" ]]; then
  echo "[skip] Combined h5ad already exists: $COMBINED_H5AD"
else
  echo "[step 1] Consolidating per-sample files..."
  MPLBACKEND=Agg "$VENV_PY" -u "$ROOT_DIR/scripts/consolidate_samples.py" \
    --input-dir "$PROCESSED_DIR" \
    --output "$COMBINED_H5AD" \
    --figdir "$FIG_DIR"
fi

# Step 1b: Optional batch correction
BATCH_MODE="${BATCH_MODE:-none}"
DEG_INPUT="$COMBINED_H5AD"
if [[ "$BATCH_MODE" == "harmony" ]]; then
  BATCHED_COMBINED="$ROOT_DIR/results/tf_atlas/processed/tf_atlas_combined_harmony.h5ad"
  if [[ -f "$BATCHED_COMBINED" ]]; then
    echo "[skip] Harmony-corrected combined h5ad already exists: $BATCHED_COMBINED"
  else
    echo "[step 1b] Applying Harmony batch correction..."
    MPLBACKEND=Agg "$VENV_PY" -u "$ROOT_DIR/scripts/apply_batch_correction.py" \
      --input "$COMBINED_H5AD" \
      --output "$BATCHED_COMBINED" \
      --figdir "$FIG_DIR" \
      --batch-key sample_id
  fi
  DEG_INPUT="$BATCHED_COMBINED"
elif [[ "$BATCH_MODE" != "none" ]]; then
  echo "[error] Unsupported BATCH_MODE=$BATCH_MODE (use: none|harmony)" >&2
  exit 1
fi

# Step 2: Differential expression
CONTROL_LABEL="${CONTROL_LABEL:-}"
if [[ -z "$CONTROL_LABEL" ]]; then
  CONTROL_LABEL="$(infer_control_label "$COMBINED_H5AD" || true)"
fi
if [[ -z "$CONTROL_LABEL" ]]; then
  echo "[error] Could not infer control label from sample_id metadata in $COMBINED_H5AD" >&2
  echo "Set CONTROL_LABEL explicitly, for example: CONTROL_LABEL=EB bash scripts/run_tf_atlas_downstream.sh" >&2
  exit 1
fi
echo "[info] Using control label: $CONTROL_LABEL"

if [[ -d "$DEG_DIR" ]] && [[ "$(find "$DEG_DIR" -name '*.csv' 2>/dev/null | wc -l)" -gt 0 ]]; then
  echo "[skip] DEG results already exist in $DEG_DIR"
else
  echo "[step 2] Running differential expression..."
  MPLBACKEND=Agg "$VENV_PY" -u "$ROOT_DIR/scripts/deg_analysis.py" \
    --input "$DEG_INPUT" \
    --group_key sample_id \
    --control_label "$CONTROL_LABEL" \
    --outdir "$DEG_DIR"
fi

# Step 3: Enrichment analysis
if [[ -d "$ENRICHMENT_DIR" ]] && [[ "$(find "$ENRICHMENT_DIR" -name '*.csv' 2>/dev/null | wc -l)" -gt 0 ]]; then
  echo "[skip] Enrichment results already exist in $ENRICHMENT_DIR"
else
  echo "[step 3] Running enrichment analysis..."
  MPLBACKEND=Agg "$VENV_PY" -u "$ROOT_DIR/scripts/enrichment_analysis.py" \
    --deg-dir "$DEG_DIR" \
    --outdir "$ENRICHMENT_DIR" \
    --control-label "$CONTROL_LABEL"
fi

echo "[done] All downstream analysis complete"
echo "  Combined h5ad: $COMBINED_H5AD"
echo "  DEG results:   $DEG_DIR"
echo "  Enrichment:    $ENRICHMENT_DIR"
echo "  Figures:       $FIG_DIR"
