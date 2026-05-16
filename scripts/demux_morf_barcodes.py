#!/usr/bin/env python3
"""Demultiplex MORF barcodes: assign TF identity to each cell in perturb samples.

Uses the TFmap CSV deposited in GEO (GSM6681047_180124_TFmap.csv.gz) to map
10x cell barcodes to their overexpressed TF ORF identity.

The TFmap has two columns (no header):
    cell_barcode,TF_label
where TF_label is one of:
    - A specific TF (e.g., "HOPX-NM_139212")
    - "AMB" (ambiguous — barcode matched multiple TFs)
    - "NA"  (no barcode detected)

This script:
1. Loads the TFmap into a barcode→TF dictionary
2. For each perturb sample h5ad, extracts the 10x barcode from obs_names
3. Looks up TF identity and adds obs columns: tf_orf, tf_gene, tf_status
4. Saves updated h5ad files

Usage:
    python3 demux_morf_barcodes.py \
        --tfmap data/tf_atlas/raw/extracted/GSM6681047_180124_TFmap.csv.gz \
        --input-dir results/tf_atlas/processed/per_sample \
        --output-dir results/tf_atlas/processed/per_sample_demuxed
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import anndata as ad
import pandas as pd


def load_tfmap(tfmap_path: Path) -> dict[str, str]:
    """Load TFmap CSV into {cell_barcode: TF_label} dict."""
    opener = gzip.open if tfmap_path.suffix == ".gz" else open
    mapping: dict[str, str] = {}
    with opener(tfmap_path, "rt") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(",", 1)
            if len(parts) == 2:
                bc, tf = parts
                mapping[bc] = tf
    print(f"[tfmap] Loaded {len(mapping):,} barcode->TF mappings")
    return mapping


def extract_10x_barcode(obs_name: str) -> str:
    """Extract the bare 10x barcode from an obs_name.

    obs_names are formatted as:
        AAACCTGAGATGGGTC-1-GSM6681039_180124_perturb_S1
    TFmap barcodes are:
        AAACCTGAGATGGGTC
    So we strip the '-1-...' suffix.
    """
    # Split on '-' and take first part (the 16bp 10x barcode)
    return obs_name.split("-")[0]


def parse_tf_gene(tf_label: str) -> str:
    """Extract gene name from TF label like 'HOPX-NM_139212' -> 'HOPX'."""
    if tf_label in ("AMB", "NA", ""):
        return tf_label
    # TF labels are formatted as GENE-NM_XXXXXX or GENE-NM_XXXXXXX
    # Split on '-NM_' to get the gene name
    m = re.match(r"^(.+?)-NM_", tf_label)
    if m:
        return m.group(1)
    # Fallback: return as-is
    return tf_label


def demux_sample(
    adata: ad.AnnData,
    tfmap: dict[str, str],
) -> ad.AnnData:
    """Add TF identity columns to an AnnData object."""
    barcodes_10x = [extract_10x_barcode(name) for name in adata.obs_names]

    tf_labels = [tfmap.get(bc, "unmapped") for bc in barcodes_10x]
    tf_genes = [parse_tf_gene(label) for label in tf_labels]

    # Status: assigned, ambiguous, undetected, unmapped
    statuses = []
    for label in tf_labels:
        if label == "AMB":
            statuses.append("ambiguous")
        elif label == "NA":
            statuses.append("undetected")
        elif label == "unmapped":
            statuses.append("unmapped")
        else:
            statuses.append("assigned")

    adata.obs["tf_orf"] = pd.Categorical(tf_labels)
    adata.obs["tf_gene"] = pd.Categorical(tf_genes)
    adata.obs["tf_status"] = pd.Categorical(statuses)

    # Summary
    status_counts = adata.obs["tf_status"].value_counts()
    n = len(adata)
    print(f"  assigned:   {status_counts.get('assigned', 0):>6} ({status_counts.get('assigned', 0)/n*100:.1f}%)")
    print(f"  ambiguous:  {status_counts.get('ambiguous', 0):>6} ({status_counts.get('ambiguous', 0)/n*100:.1f}%)")
    print(f"  undetected: {status_counts.get('undetected', 0):>6} ({status_counts.get('undetected', 0)/n*100:.1f}%)")
    print(f"  unmapped:   {status_counts.get('unmapped', 0):>6} ({status_counts.get('unmapped', 0)/n*100:.1f}%)")

    return adata


def main() -> None:
    ap = argparse.ArgumentParser(description="Demultiplex MORF barcodes onto perturb samples")
    ap.add_argument("--tfmap", required=True, help="Path to TFmap CSV (e.g. GSM6681047_180124_TFmap.csv.gz)")
    ap.add_argument("--input-dir", required=True, help="Directory with per-sample processed h5ad files")
    ap.add_argument("--output-dir", required=True, help="Output directory for demuxed h5ad files")
    ap.add_argument("--perturb-pattern", default="perturb", help="Pattern to identify perturb samples (default: 'perturb')")
    args = ap.parse_args()

    tfmap_path = Path(args.tfmap)
    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    tfmap = load_tfmap(tfmap_path)

    # Find perturb sample h5ad files
    h5ad_files = sorted(input_dir.glob("*_processed.h5ad"))
    perturb_files = [f for f in h5ad_files if args.perturb_pattern in f.name]

    if not perturb_files:
        print(f"[error] No perturb samples found matching '{args.perturb_pattern}' in {input_dir}")
        return

    print(f"[discover] {len(perturb_files)} perturb samples")

    total_assigned = 0
    total_cells = 0

    for h5ad_path in perturb_files:
        sample_name = h5ad_path.stem.replace("_processed", "")
        print(f"\n[demux] {sample_name}")

        adata = ad.read_h5ad(h5ad_path)
        total_cells += len(adata)

        adata = demux_sample(adata, tfmap)
        total_assigned += (adata.obs["tf_status"] == "assigned").sum()

        out_path = output_dir / h5ad_path.name
        adata.write(out_path)
        print(f"  -> {out_path}")

    print(f"\n[summary] {total_assigned:,}/{total_cells:,} cells assigned "
          f"({total_assigned/total_cells*100:.1f}%) across {len(perturb_files)} samples")

    # Also print top TFs
    print(f"\n[info] To see TF distribution, load any demuxed h5ad and check adata.obs['tf_gene'].value_counts()")


if __name__ == "__main__":
    main()
