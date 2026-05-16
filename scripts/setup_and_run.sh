#!/usr/bin/env bash
set -euo pipefail

# ============================================================================
# Bootstrap script: sets up the environment, downloads data, and runs the
# full TF Atlas pipeline from scratch.
#
# Run from the repo root:
#   bash scripts/setup_and_run.sh
#
# What it does:
#   1. Creates .venv and installs dependencies
#   2. Downloads GSE216481_RAW.tar (~18GB) from GEO
#   3. Extracts per-sample 10x MTX triples
#   4. Runs per-sample QC + preprocessing (30 samples)
#   5. Consolidates into a combined h5ad (outer join)
#   6. Optionally applies Harmony batch correction (BATCH_MODE=harmony)
#   7. Runs condition-level differential expression
#   8. Runs condition-level enrichment analysis
#   9. Demultiplexes MORF barcodes on perturb samples
#  10. Runs per-TF differential expression + enrichment
#
# Safe to re-run: each step skips if its output already exists.
# ============================================================================

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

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

echo "============================================"
echo "  TF Atlas Pipeline — Full Bootstrap"
echo "  Working directory: $ROOT_DIR"
echo "============================================"

# ----- Step 1: Virtual environment -----------------------------------------
if [[ ! -f .venv/bin/python ]]; then
  echo ""
  echo "[step 1] Creating virtual environment..."
  python3 -m venv .venv
  .venv/bin/pip install --upgrade pip -q
  .venv/bin/pip install -r requirements.txt -q
  echo "[step 1] Done."
else
  echo ""
  echo "[step 1] Virtual environment already exists."
fi

VENV_PY="$ROOT_DIR/.venv/bin/python"

# ----- Step 2: Download + extract GEO data ---------------------------------
echo ""
echo "[step 2] Downloading and extracting GSE216481..."
"$VENV_PY" -u scripts/download_gse216481.py \
  --dest data/tf_atlas/raw

# ----- Step 3: Per-sample QC + preprocessing --------------------------------
echo ""
echo "[step 3] Running per-sample QC + preprocessing (30 samples)..."
echo "         This will take a while. Logs in results/tf_atlas/logs/"

bash scripts/run_tf_atlas_full_per_sample_nohup.sh

# Count results
n_done=$(find results/tf_atlas/processed/per_sample -name '*_processed.h5ad' 2>/dev/null | wc -l)
echo "[step 3] Done: $n_done samples processed."

if [[ "$n_done" -eq 0 ]]; then
  echo "[error] No samples were processed. Check logs in results/tf_atlas/logs/" >&2
  exit 1
fi

# ----- Step 4: Consolidate --------------------------------------------------
COMBINED="results/tf_atlas/processed/tf_atlas_combined.h5ad"
if [[ -f "$COMBINED" ]]; then
  echo ""
  echo "[step 4] Combined h5ad already exists: $COMBINED"
else
  echo ""
  echo "[step 4] Consolidating $n_done samples into combined h5ad..."
  MPLBACKEND=Agg "$VENV_PY" -u scripts/consolidate_samples.py \
    --input-dir results/tf_atlas/processed/per_sample \
    --output "$COMBINED" \
    --figdir results/tf_atlas/figures/combined \
    --join outer
fi

# ----- Step 4b: Optional batch correction ----------------------------------
BATCH_MODE="${BATCH_MODE:-none}"
DEG_INPUT="$COMBINED"
if [[ "$BATCH_MODE" == "harmony" ]]; then
  BATCHED_COMBINED="results/tf_atlas/processed/tf_atlas_combined_harmony.h5ad"
  if [[ -f "$BATCHED_COMBINED" ]]; then
    echo ""
    echo "[step 4b] Harmony-corrected combined h5ad already exists: $BATCHED_COMBINED"
  else
    echo ""
    echo "[step 4b] Applying Harmony batch correction..."
    MPLBACKEND=Agg "$VENV_PY" -u scripts/apply_batch_correction.py \
      --input "$COMBINED" \
      --output "$BATCHED_COMBINED" \
      --figdir results/tf_atlas/figures/combined \
      --batch-key sample_id
  fi
  DEG_INPUT="$BATCHED_COMBINED"
elif [[ "$BATCH_MODE" != "none" ]]; then
  echo "[error] Unsupported BATCH_MODE=$BATCH_MODE (use: none|harmony)" >&2
  exit 1
fi

# ----- Step 5: Differential expression --------------------------------------
DEG_DIR="results/tf_atlas/deg"
CONTROL_LABEL="${CONTROL_LABEL:-}"
if [[ -z "$CONTROL_LABEL" ]]; then
  CONTROL_LABEL="$(infer_control_label "$DEG_INPUT" || true)"
fi
if [[ -z "$CONTROL_LABEL" ]]; then
  echo "[error] Could not infer control label from sample_id metadata in $DEG_INPUT" >&2
  echo "Set CONTROL_LABEL explicitly, for example: CONTROL_LABEL=EB bash scripts/setup_and_run.sh" >&2
  exit 1
fi
echo "[info] Using control label: $CONTROL_LABEL"

if [[ -d "$DEG_DIR" ]] && [[ "$(find "$DEG_DIR" -name '*.csv' 2>/dev/null | wc -l)" -gt 0 ]]; then
  echo ""
  echo "[step 5] DEG results already exist in $DEG_DIR"
else
  echo ""
  echo "[step 5] Running differential expression..."
  MPLBACKEND=Agg "$VENV_PY" -u scripts/deg_analysis.py \
    --input "$DEG_INPUT" \
    --group_key sample_id \
    --control_label "$CONTROL_LABEL" \
    --outdir "$DEG_DIR"
fi

# ----- Step 6: Enrichment analysis ------------------------------------------
ENRICH_DIR="results/tf_atlas/enrichment"
if [[ -d "$ENRICH_DIR" ]] && [[ "$(find "$ENRICH_DIR" -name '*.csv' 2>/dev/null | wc -l)" -gt 0 ]]; then
  echo ""
  echo "[step 6] Enrichment results already exist in $ENRICH_DIR"
else
  echo ""
  echo "[step 6] Running enrichment analysis..."
  MPLBACKEND=Agg "$VENV_PY" -u scripts/enrichment_analysis.py \
    --deg-dir "$DEG_DIR" \
    --outdir "$ENRICH_DIR" \
    --control-label "$CONTROL_LABEL"
fi

# ----- Step 7: MORF barcode demultiplexing ----------------------------------
DEMUX_DIR="results/tf_atlas/processed/per_sample_demuxed"
TFMAP="data/tf_atlas/raw/extracted/GSM6681047_180124_TFmap.csv.gz"

if [[ -d "$DEMUX_DIR" ]] && [[ "$(find "$DEMUX_DIR" -name '*_processed.h5ad' 2>/dev/null | wc -l)" -gt 0 ]]; then
  echo ""
  echo "[step 7] Demuxed perturb samples already exist in $DEMUX_DIR"
else
  if [[ -f "$TFMAP" ]]; then
    echo ""
    echo "[step 7] Demultiplexing MORF barcodes on perturb samples..."
    "$VENV_PY" -u scripts/demux_morf_barcodes.py \
      --tfmap "$TFMAP" \
      --input-dir results/tf_atlas/processed/per_sample \
      --output-dir "$DEMUX_DIR"
  else
    echo ""
    echo "[step 7] TFmap not found ($TFMAP), skipping demux"
  fi
fi

# ----- Step 8: Per-TF DE + enrichment --------------------------------------
PERTURB_COMBINED="results/tf_atlas/processed/perturb_combined_with_eb.h5ad"
PERTURB_COMBINED_LEGACY="results/tf_atlas/processed/perturb_combined.h5ad"
DEG_PER_TF_DIR="results/tf_atlas/deg_per_tf"
ENRICH_PER_TF_DIR="results/tf_atlas/enrichment_per_tf"
PROCESSED_PER_SAMPLE_DIR="results/tf_atlas/processed/per_sample"

if [[ -f "$PERTURB_COMBINED" ]]; then
  echo ""
  echo "[step 8] Per-TF combined h5ad already exists: $PERTURB_COMBINED"
else
  n_demuxed=$(find "$DEMUX_DIR" -name '*_processed.h5ad' 2>/dev/null | wc -l)
  if [[ "$n_demuxed" -gt 0 ]]; then
    echo ""
    echo "[step 8] Running per-TF consolidation + DE analysis (vs EB control)..."
    # Use EB samples as the negative control reference (preferred over one-vs-rest).
    # GFP/mCherry controls are absent from the deposited TFmap; EB cells are the
    # next best alternative (untransfected, same cell type).
    MPLBACKEND=Agg "$VENV_PY" -u scripts/consolidate_perturb_demuxed.py \
      --input-dir "$DEMUX_DIR" \
      --eb-dir "$PROCESSED_PER_SAMPLE_DIR" \
      --output "$PERTURB_COMBINED" \
      --deg-outdir "$DEG_PER_TF_DIR" \
      --figdir results/tf_atlas/figures/perturb \
      --join outer
  else
    echo ""
    echo "[step 8] No demuxed samples found, skipping per-TF analysis"
  fi
fi

if [[ -d "$DEG_PER_TF_DIR/specific" ]] && [[ "$(find "$DEG_PER_TF_DIR/specific" -name '*.csv' 2>/dev/null | wc -l)" -gt 0 ]]; then
  if [[ -d "$ENRICH_PER_TF_DIR" ]] && [[ "$(find "$ENRICH_PER_TF_DIR" -name '*.csv' 2>/dev/null | wc -l)" -gt 0 ]]; then
    echo "[step 8] Per-TF enrichment results already exist in $ENRICH_PER_TF_DIR"
  else
    echo "[step 8] Running per-TF enrichment analysis (vs EB specific DEGs)..."
    MPLBACKEND=Agg "$VENV_PY" -u scripts/enrichment_analysis.py \
      --deg-dir "$DEG_PER_TF_DIR/specific" \
      --outdir "$ENRICH_PER_TF_DIR" \
      --control-label EB_specific \
      --skip-gsea
  fi
elif [[ -d "$DEG_PER_TF_DIR" ]] && [[ "$(find "$DEG_PER_TF_DIR" -name '*.csv' 2>/dev/null | wc -l)" -gt 0 ]]; then
  if [[ -d "$ENRICH_PER_TF_DIR" ]] && [[ "$(find "$ENRICH_PER_TF_DIR" -name '*.csv' 2>/dev/null | wc -l)" -gt 0 ]]; then
    echo "[step 8] Per-TF enrichment results already exist in $ENRICH_PER_TF_DIR"
  else
    echo "[step 8] Running per-TF enrichment analysis..."
    MPLBACKEND=Agg "$VENV_PY" -u scripts/enrichment_analysis.py \
      --deg-dir "$DEG_PER_TF_DIR" \
      --outdir "$ENRICH_PER_TF_DIR" \
      --control-label rest
  fi
fi

# ----- Summary --------------------------------------------------------------
echo ""
echo "============================================"
echo "  Pipeline complete!"
echo "============================================"
echo "  Processed samples: $n_done"
echo "  Combined h5ad:     $COMBINED"
echo "  DEG input h5ad:    $DEG_INPUT"
echo "  DEG results:       $DEG_DIR"
echo "  Enrichment:        $ENRICH_DIR"
echo "  Per-TF combined:   $PERTURB_COMBINED"
echo "  Per-TF DEGs:       $DEG_PER_TF_DIR"
echo "  Per-TF enrichment: $ENRICH_PER_TF_DIR"
echo "  Figures:           results/tf_atlas/figures/"
echo "============================================"
