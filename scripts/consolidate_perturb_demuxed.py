#!/usr/bin/env python3
"""Consolidate demuxed perturb samples and run per-TF differential expression.

Takes the 8 perturb samples with MORF barcode annotations (tf_gene, tf_status),
filters to confidently assigned cells, consolidates, re-clusters, and runs
per-TF DE to identify genes specifically up/downregulated by each TF.

Two reference modes are supported:
  one-vs-rest (default): each TF compared against all other TF-expressing cells.
  EB control (--eb-dir): each TF compared against untransfected embryoid body
      cells, which is the proper negative control used in Joung et al. (2023).
      GFP and mCherry negative controls are absent from the deposited TFmap
      (GSM6681047), so the EB samples are the best available alternative.

Usage:
    # Original one-vs-rest mode
    python3 consolidate_perturb_demuxed.py \
        --input-dir results/tf_atlas/processed/per_sample_demuxed \
        --output results/tf_atlas/processed/perturb_combined.h5ad \
        --deg-outdir results/tf_atlas/deg_per_tf \
        --figdir results/tf_atlas/figures/perturb

    # With EB controls (recommended)
    python3 consolidate_perturb_demuxed.py \
        --input-dir results/tf_atlas/processed/per_sample_demuxed \
        --eb-dir results/tf_atlas/processed/per_sample \
        --output results/tf_atlas/processed/perturb_combined_with_eb.h5ad \
        --deg-outdir results/tf_atlas/deg_per_tf \
        --figdir results/tf_atlas/figures/perturb
"""

from __future__ import annotations

import argparse
import math
import pathlib
import re

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import scipy.sparse as sp


_EB_LABEL = "EB_control"
_NON_TF = frozenset({"AMB", "NA", "unmapped", "undetected", _EB_LABEL})


def load_and_merge(input_dir: pathlib.Path, join: str = "outer") -> ad.AnnData:
    """Load demuxed perturb h5ad files and concatenate."""
    h5ad_files = sorted(input_dir.glob("*_processed.h5ad"))
    if not h5ad_files:
        raise FileNotFoundError(f"No *_processed.h5ad in {input_dir}")

    adatas = []
    for fpath in h5ad_files:
        print(f"[load] {fpath.name}", flush=True)
        a = sc.read_h5ad(fpath)
        if not sp.issparse(a.X):
            a.X = sp.csr_matrix(a.X)
        adatas.append(a)

    print(f"[concat] {len(adatas)} samples, join={join}", flush=True)
    combined = ad.concat(adatas, join=join, label="sample_id",
                         keys=[a.obs["sample_id"].iloc[0] for a in adatas],
                         merge="same", index_unique="-")
    del adatas

    if not sp.issparse(combined.X):
        combined.X = sp.csr_matrix(combined.X)

    print(f"[concat] {combined.shape[0]} cells x {combined.shape[1]} genes", flush=True)
    return combined


def load_eb_controls(eb_dir: pathlib.Path, join: str = "outer") -> ad.AnnData | None:
    """Load EB (untransfected embryoid body) h5ad files as negative controls.

    The GFP and mCherry controls (TFORF3549/3550) whose 24-bp barcodes appear
    in mmc2.xlsx Table S1A are absent from the deposited TFmap file
    (GSM6681047_180124_TFmap.csv.gz).  The EB samples are the best available
    substitute: untransfected cells grown under identical conditions that serve
    as the reference in Joung et al. (2023) condition-level comparisons.

    Cells are labelled tf_gene='EB_control', tf_status='control' so they can
    be used as the reference group in rank_genes_groups.
    """
    h5ad_files = sorted(eb_dir.glob("*EB*_processed.h5ad"))
    if not h5ad_files:
        print(f"[load_eb] No *EB*_processed.h5ad found in {eb_dir} -- "
              "falling back to one-vs-rest", flush=True)
        return None

    adatas = []
    for fpath in h5ad_files:
        print(f"[load_eb] {fpath.name}", flush=True)
        a = sc.read_h5ad(fpath)
        if not sp.issparse(a.X):
            a.X = sp.csr_matrix(a.X)
        # Add control labels so rank_genes_groups can use them as reference
        a.obs["tf_gene"] = _EB_LABEL
        a.obs["tf_orf"] = _EB_LABEL
        a.obs["tf_status"] = "control"
        adatas.append(a)

    if len(adatas) == 1:
        eb_combined = adatas[0]
    else:
        eb_combined = ad.concat(
            adatas, join=join, label="sample_id",
            keys=[a.obs["sample_id"].iloc[0] for a in adatas],
            merge="same", index_unique="-",
        )
    del adatas

    if not sp.issparse(eb_combined.X):
        eb_combined.X = sp.csr_matrix(eb_combined.X)

    print(f"[load_eb] {eb_combined.shape[0]} EB control cells x "
          f"{eb_combined.shape[1]} genes", flush=True)
    return eb_combined


def run_dim_reduction(adata: ad.AnnData, n_pcs: int = 50, leiden_res: float = 1.0) -> None:
    """Scale, PCA, neighbors, UMAP, Leiden on the combined object."""
    sc.pp.scale(adata, max_value=10, zero_center=False)
    sc.tl.pca(adata, n_comps=n_pcs, svd_solver="arpack", zero_center=False)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=n_pcs)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=leiden_res)


def run_per_tf_de(adata: ad.AnnData, deg_outdir: pathlib.Path,
                  min_cells: int = 20,
                  reference: str = "rest") -> pd.DataFrame:
    """Run per-TF DE using Wilcoxon rank-sum test.

    When reference='rest', uses one-vs-rest (all other TF-expressing cells).
    When reference='EB_control', uses untransfected EB cells as the baseline,
    which is the proper negative control and matches the design in Joung et al.

    Only includes TFs with at least min_cells assigned cells.
    Returns a summary DataFrame of DEG counts per TF.
    """
    deg_outdir.mkdir(parents=True, exist_ok=True)

    tf_counts = adata.obs["tf_gene"].value_counts()
    valid_tfs = tf_counts[tf_counts >= min_cells].index.tolist()
    # Remove non-TF labels
    valid_tfs = [t for t in valid_tfs if t not in _NON_TF]
    print(f"[deg] {len(valid_tfs)} TFs with >= {min_cells} cells | "
          f"reference='{reference}'", flush=True)

    if reference != "rest" and reference not in adata.obs["tf_gene"].values:
        raise ValueError(
            f"Reference group '{reference}' not found in adata.obs['tf_gene']. "
            "Make sure EB control cells were included before calling this function."
        )

    # Run rank_genes_groups
    sc.tl.rank_genes_groups(adata, groupby="tf_gene", groups=valid_tfs,
                            reference=reference, method="wilcoxon",
                            key_added="rank_genes_tf")

    # Use threshold matching the reference type:
    # vs-EB has higher power, so we keep the same threshold (consistent reporting)
    lfc_threshold = 0.5
    ctrl_label = reference.replace(" ", "_")

    summary_rows = []
    for tf in valid_tfs:
        df = sc.get.rank_genes_groups_df(adata, group=tf, key="rank_genes_tf")
        # Filter significant DEGs
        sig = df[(df["pvals_adj"] < 0.05) & (df["logfoldchanges"].abs() > lfc_threshold)]
        up = sig[sig["logfoldchanges"] > 0]
        down = sig[sig["logfoldchanges"] < 0]

        out_path = deg_outdir / f"deg_wilcoxon_{tf}_vs_{ctrl_label}.csv"
        df.to_csv(out_path, index=False)

        summary_rows.append({
            "tf_gene": tf,
            "n_cells": int(tf_counts[tf]),
            "n_deg_total": len(sig),
            "n_deg_up": len(up),
            "n_deg_down": len(down),
            "top_up_genes": ", ".join(up.nlargest(5, "logfoldchanges")["names"].tolist()),
            "top_down_genes": ", ".join(down.nsmallest(5, "logfoldchanges")["names"].tolist()),
        })

    summary = pd.DataFrame(summary_rows).sort_values("n_deg_total", ascending=False)
    summary_fname = (
        "deg_summary_per_tf_vs_EB.csv" if reference != "rest"
        else "deg_summary_per_tf.csv"
    )
    summary.to_csv(deg_outdir / summary_fname, index=False)
    print(f"[deg] Saved {len(valid_tfs)} TF DEG files to {deg_outdir}", flush=True)
    return summary


def plot_figures(adata: ad.AnnData, figdir: pathlib.Path, summary: pd.DataFrame,
                 reference: str = "rest") -> None:
    """Generate UMAP and summary plots."""
    figdir.mkdir(parents=True, exist_ok=True)

    # UMAP colored by TF status
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.umap(adata, color="tf_status", ax=ax, show=False)
    fig.savefig(figdir / "umap_tf_status.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # UMAP colored by tf_gene (top 20 TFs + "other")
    top20 = adata.obs["tf_gene"].value_counts().head(20).index.tolist()
    adata.obs["tf_gene_top20"] = adata.obs["tf_gene"].apply(
        lambda x: x if x in top20 else "other"
    )
    fig, ax = plt.subplots(figsize=(12, 8))
    sc.pl.umap(adata, color="tf_gene_top20", ax=ax, show=False)
    fig.savefig(figdir / "umap_tf_gene_top20.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # UMAP by leiden cluster
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.umap(adata, color="leiden", ax=ax, show=False)
    fig.savefig(figdir / "umap_leiden.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # Bar plot of DEG counts per TF (top 30)
    ctrl_desc = "EB control" if reference != "rest" else "one-vs-rest"
    if len(summary) > 0:
        top_tfs = summary.head(30)
        fig, ax = plt.subplots(figsize=(12, 6))
        ax.barh(range(len(top_tfs)), top_tfs["n_deg_up"], label="Up", color="#d62728")
        ax.barh(range(len(top_tfs)), -top_tfs["n_deg_down"], label="Down", color="#1f77b4")
        ax.set_yticks(range(len(top_tfs)))
        ax.set_yticklabels(top_tfs["tf_gene"])
        ax.set_xlabel("Number of DEGs (|logFC| > 0.5, adj.p < 0.05)")
        ax.set_title(f"Differentially Expressed Genes per TF ({ctrl_desc})")
        ax.legend()
        ax.invert_yaxis()
        fig.tight_layout()
        fig.savefig(figdir / "deg_counts_per_tf.png", dpi=150, bbox_inches="tight")
        plt.close(fig)

    # TF cell count distribution
    tf_counts = adata.obs.loc[adata.obs["tf_status"] == "assigned", "tf_gene"].value_counts()
    fig, ax = plt.subplots(figsize=(14, 6))
    tf_counts.head(40).plot.bar(ax=ax)
    ax.set_ylabel("Number of cells")
    ax.set_title("Cell count per TF (top 40)")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
    fig.tight_layout()
    fig.savefig(figdir / "cell_counts_per_tf.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"[plot] Saved figures to {figdir}", flush=True)


def subtract_background_from_eb_degs(
    deg_outdir: pathlib.Path,
    background_fraction: float = 0.70,
    lfc_threshold: float = 0.5,
    fdr_threshold: float = 0.05,
) -> pd.DataFrame:
    """Remove transduction/batch background from vs-EB DEG results.

    When EB cells (different batch + no transduction) are used as the DE
    reference, all TF-expressing cells share a common "transduction signal"
    relative to EB.  Genes that appear as significant DEGs in >=background_fraction
    of TF groups are likely batch or transduction artifacts, not TF-specific.

    This function identifies those background genes and saves per-TF files
    containing only the TF-specific DEGs (vs-EB minus background) alongside
    a cleaned summary CSV.

    Returns the cleaned summary DataFrame.
    """
    from collections import Counter

    files = sorted(deg_outdir.glob("deg_wilcoxon_*_vs_EB_control.csv"))
    if not files:
        print("[background] No vs_EB_control DEG files found -- skipping", flush=True)
        return pd.DataFrame()

    print(f"[background] Loading {len(files)} vs-EB DEG files ...", flush=True)
    per_tf: dict[str, pd.DataFrame] = {}
    significant: dict[str, set[str]] = {}
    for f in files:
        tf = f.stem.replace("deg_wilcoxon_", "").replace("_vs_EB_control", "")
        df = pd.read_csv(f)
        sig_mask = (df["pvals_adj"] < fdr_threshold) & (df["logfoldchanges"].abs() > lfc_threshold)
        per_tf[tf] = df
        significant[tf] = set(df.loc[sig_mask, "names"].tolist())

    n_tfs = len(per_tf)
    gene_counts = Counter(g for genes in significant.values() for g in genes)
    thresh = math.ceil(background_fraction * n_tfs)
    background_genes = frozenset(g for g, c in gene_counts.items() if c >= thresh)

    print(f"[background] {len(background_genes)} background genes "
          f"(DE in >={background_fraction:.0%} of {n_tfs} TFs) identified "
          f"and removed", flush=True)

    specific_dir = deg_outdir / "specific"
    specific_dir.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    for tf, df in per_tf.items():
        sig_mask = (df["pvals_adj"] < fdr_threshold) & (df["logfoldchanges"].abs() > lfc_threshold)
        specific_mask = sig_mask & ~df["names"].isin(background_genes)
        specific = df[specific_mask]
        up = specific[specific["logfoldchanges"] > 0]
        down = specific[specific["logfoldchanges"] < 0]

        out_path = specific_dir / f"deg_wilcoxon_{tf}_vs_EB_specific.csv"
        df[specific_mask].to_csv(out_path, index=False)

        summary_rows.append({
            "tf_gene": tf,
            "n_deg_vs_eb_raw": len(significant[tf]),
            "n_deg_specific": len(specific),
            "n_deg_up": len(up),
            "n_deg_down": len(down),
            "top_up_genes": ", ".join(up.nlargest(5, "logfoldchanges")["names"].tolist()),
            "top_down_genes": ", ".join(down.nsmallest(5, "logfoldchanges")["names"].tolist()),
        })

    summary = pd.DataFrame(summary_rows).sort_values("n_deg_specific", ascending=False)
    summary_path = deg_outdir / "specific" / "deg_summary_per_tf_vs_EB_specific.csv"
    summary.to_csv(summary_path, index=False)

    # Save background gene list for reference
    bg_path = deg_outdir / "background_genes_transduction_batch.csv"
    pd.DataFrame(sorted(background_genes), columns=["gene"]).to_csv(bg_path, index=False)

    print(f"[background] Specific DEG files saved to {specific_dir}", flush=True)
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--eb-dir", default=None,
                    help="Directory containing EB processed h5ad files. "
                         "When provided, EB cells are used as the DE reference "
                         "instead of one-vs-rest. Use the per_sample/ directory "
                         "(e.g. results/tf_atlas/processed/per_sample).")
    ap.add_argument("--deg-outdir", default="results/tf_atlas/deg_per_tf")
    ap.add_argument("--figdir", default="results/tf_atlas/figures/perturb")
    ap.add_argument("--join", default="outer", choices=["inner", "outer"])
    ap.add_argument("--min-cells", type=int, default=20,
                    help="Minimum cells per TF for DE analysis")
    args = ap.parse_args()

    input_dir = pathlib.Path(args.input_dir)
    output = pathlib.Path(args.output)
    deg_outdir = pathlib.Path(args.deg_outdir)
    figdir = pathlib.Path(args.figdir)

    # 1. Load and merge perturb samples
    combined = load_and_merge(input_dir, join=args.join)

    # 2. Optionally load EB controls
    eb_combined = None
    if args.eb_dir:
        eb_combined = load_eb_controls(pathlib.Path(args.eb_dir), join=args.join)

    # 3. Filter to assigned + control cells
    if eb_combined is not None:
        # Keep assigned TF cells only from perturb side
        assigned = combined[combined.obs["tf_status"] == "assigned"].copy()
        n_total = len(combined)
        print(f"[filter] {assigned.shape[0]}/{n_total} assigned perturb cells",
              flush=True)
        print(f"[concat] Merging {assigned.shape[0]} assigned + "
              f"{eb_combined.shape[0]} EB control cells", flush=True)
        combined = ad.concat(
            [assigned, eb_combined], join=args.join,
            index_unique="-",
        )
        del assigned, eb_combined
        if not sp.issparse(combined.X):
            combined.X = sp.csr_matrix(combined.X)
        reference = _EB_LABEL
        print(f"[filter] Combined: {combined.shape[0]} cells x "
              f"{combined.shape[1]} genes | reference='{reference}'", flush=True)
    else:
        assigned_mask = combined.obs["tf_status"] == "assigned"
        n_total = len(combined)
        combined = combined[assigned_mask].copy()
        print(f"[filter] {combined.shape[0]}/{n_total} assigned cells", flush=True)
        reference = "rest"

    # 4. Dimensionality reduction on the merged object
    print("[dim] Running PCA/UMAP/Leiden...", flush=True)
    run_dim_reduction(combined)

    # 5. Save combined h5ad
    output.parent.mkdir(parents=True, exist_ok=True)
    combined.write(output)
    print(f"[save] {output}", flush=True)

    # 6. Per-TF DE
    print("[deg] Running per-TF differential expression...", flush=True)
    summary = run_per_tf_de(combined, deg_outdir, min_cells=args.min_cells,
                            reference=reference)
    print(summary[["tf_gene", "n_cells", "n_deg_total", "n_deg_up", "n_deg_down"]].head(20).to_string())

    # 7. Figures
    plot_figures(combined, figdir, summary, reference=reference)

    # 8. If EB control was used, subtract the transduction/batch background
    if reference == _EB_LABEL:
        print("[background] Subtracting transduction/batch background from "
              "vs-EB DEG results ...", flush=True)
        specific_summary = subtract_background_from_eb_degs(deg_outdir)
        n_with_signal = (specific_summary["n_deg_specific"] > 0).sum()
        print(f"[background] {n_with_signal}/{len(specific_summary)} TFs have "
              f"specific DEGs after background removal")
        print(specific_summary[["tf_gene", "n_deg_vs_eb_raw", "n_deg_specific",
                                 "n_deg_up", "n_deg_down"]].head(20).to_string())

    print(f"\n[done] {combined.shape[0]} cells, {len(summary)} TFs analyzed "
          f"(reference='{reference}')")


if __name__ == "__main__":
    main()
