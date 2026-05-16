#!/usr/bin/env python3
"""Batch correction on perturb samples and comparison with Joung et al. rankings.

Task 7: Apply Harmony batch correction across the 8 perturb replicates,
        re-run UMAP/Leiden, and compare with uncorrected embedding.

Task 8: Compare our per-TF DEG counts with Joung et al. Table S1B rankings
        to validate that TFs we identify as strong remodelers are also
        highly ranked in the original study.

Usage:
    MPLBACKEND=Agg python3 batch_correction_and_ranking.py
"""

from __future__ import annotations

import os
os.environ.setdefault("MPLBACKEND", "Agg")

import pathlib

import anndata as ad
import harmonypy
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import spearmanr


ROOT = pathlib.Path(__file__).resolve().parents[1]
SUPPLEMENTARY_DIR = ROOT / "source_materials"
PERTURB_H5AD = ROOT / "results/tf_atlas/processed/perturb_combined.h5ad"
MMC2 = SUPPLEMENTARY_DIR / "mmc2.xlsx"
DEG_SUMMARY = ROOT / "results/tf_atlas/deg_per_tf/deg_summary_per_tf.csv"
FIGDIR = ROOT / "results/tf_atlas/figures/perturb"
PAPER_FIGDIR = ROOT / "paper" / "figures"


def run_harmony(adata: ad.AnnData, batch_key: str = "sample_id",
                n_pcs: int = 50) -> ad.AnnData:
    """Apply Harmony batch correction and re-compute UMAP/Leiden."""
    print("[harmony] Running Harmony integration...", flush=True)

    # Harmony operates on the PCA embedding
    pca_matrix = adata.obsm["X_pca"][:, :n_pcs]

    # Run Harmony
    ho = harmonypy.run_harmony(
        pca_matrix,
        adata.obs,
        batch_key,
        max_iter_harmony=20,
    )
    # ho.Z_corr shape is (n_pcs, n_cells) or (n_cells, n_pcs) depending on version
    z = ho.Z_corr
    if z.shape[0] == pca_matrix.shape[1]:  # (n_pcs, n_cells) -> transpose
        z = z.T
    adata.obsm["X_pca_harmony"] = np.array(z)

    # Re-compute neighbors/UMAP/Leiden on corrected embedding
    print("[harmony] Re-computing neighbors/UMAP/Leiden...", flush=True)
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=10)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=1.0)

    return adata


def plot_batch_correction(adata_before: ad.AnnData, adata_after: ad.AnnData,
                          figdir: pathlib.Path) -> None:
    """Plot before/after UMAP colored by sample_id."""
    figdir.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, 2, figsize=(18, 7))

    sc.pl.umap(adata_before, color="sample_id", ax=axes[0], show=False,
               title="Before Harmony", legend_loc="none")
    sc.pl.umap(adata_after, color="sample_id", ax=axes[1], show=False,
               title="After Harmony", legend_loc="none")

    fig.suptitle("Batch Correction: Perturb Samples by Replicate", fontsize=14)
    fig.tight_layout()
    fig.savefig(figdir / "harmony_before_after_sample.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # Also by TF gene
    fig, axes = plt.subplots(1, 2, figsize=(18, 7))

    # Top 15 TFs for coloring
    top15 = adata_after.obs["tf_gene"].value_counts().head(15).index.tolist()
    for ad_obj in [adata_before, adata_after]:
        ad_obj.obs["tf_gene_top15"] = ad_obj.obs["tf_gene"].apply(
            lambda x: x if x in top15 else "other"
        )

    sc.pl.umap(adata_before, color="tf_gene_top15", ax=axes[0], show=False,
               title="Before Harmony (by TF)")
    sc.pl.umap(adata_after, color="tf_gene_top15", ax=axes[1], show=False,
               title="After Harmony (by TF)")

    fig.suptitle("Batch Correction: Perturb Samples by TF Identity", fontsize=14)
    fig.tight_layout()
    fig.savefig(figdir / "harmony_before_after_tf.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"[plot] Saved Harmony comparison figures to {figdir}", flush=True)


def compare_with_joung_rankings(deg_summary_path: pathlib.Path,
                                 mmc2_path: pathlib.Path,
                                 figdir: pathlib.Path) -> pd.DataFrame:
    """Compare our per-TF DEG counts with Joung et al. Table S1B rankings."""
    print("[ranking] Comparing with Joung et al. Table S1B...", flush=True)

    # Load our DEG summary
    our = pd.read_csv(deg_summary_path)

    # Load Joung rankings
    joung = pd.read_excel(mmc2_path, sheet_name="Table S1B", header=0)

    # Joung has Gene Name column — match against our tf_gene
    # Some TFs appear multiple times (different isoforms) — take best rank
    joung_best = joung.groupby("Gene Name").agg({
        "Average Rank": "min",
        "scRNA-seq Rank": "min",
        "Arrayed Rank": "min",
    }).reset_index()
    joung_best.columns = ["tf_gene", "joung_avg_rank", "joung_scrna_rank", "joung_arrayed_rank"]

    # Merge
    merged = our.merge(joung_best, on="tf_gene", how="inner")
    print(f"[ranking] {len(merged)} TFs in common between our analysis and Joung Table S1B")

    if len(merged) < 3:
        print("[ranking] Too few overlapping TFs for meaningful comparison")
        return merged

    # Compute correlations
    for rank_col in ["joung_avg_rank", "joung_scrna_rank"]:
        valid = merged.dropna(subset=[rank_col, "n_deg_total"])
        if len(valid) >= 3:
            rho, pval = spearmanr(valid["n_deg_total"], valid[rank_col])
            # Note: negative correlation expected (more DEGs = better/lower rank)
            print(f"[ranking] Spearman correlation (n_deg vs {rank_col}): "
                  f"rho={rho:.3f}, p={pval:.4f} (n={len(valid)})")

    # Plot: scatter of our DEG count vs Joung rank
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    for ax, rank_col, title in [
        (axes[0], "joung_avg_rank", "Average Rank"),
        (axes[1], "joung_scrna_rank", "scRNA-seq Rank"),
    ]:
        valid = merged.dropna(subset=[rank_col])
        ax.scatter(valid["n_deg_total"], valid[rank_col], s=60, alpha=0.7, edgecolors="black", linewidths=0.5)

        # Label points
        for _, row in valid.iterrows():
            ax.annotate(row["tf_gene"], (row["n_deg_total"], row[rank_col]),
                       fontsize=7, ha="left", va="bottom",
                       xytext=(3, 3), textcoords="offset points")

        # Correlation annotation
        if len(valid) >= 3:
            rho, pval = spearmanr(valid["n_deg_total"], valid[rank_col])
            ax.text(0.95, 0.95, f"Spearman $\\rho$ = {rho:.2f}\np = {pval:.3f}",
                   transform=ax.transAxes, ha="right", va="top",
                   fontsize=9, bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.5))

        ax.set_xlabel("Number of DEGs (our analysis)", fontsize=10)
        ax.set_ylabel(f"Joung et al. {title} (lower = better)", fontsize=10)
        ax.set_title(f"Our DEG Count vs. Joung {title}")

    fig.suptitle("Validation: Per-TF Signatures vs. Joung et al. (2023) Rankings",
                 fontsize=13, fontweight="bold")
    fig.tight_layout()

    out_path = figdir / "joung_ranking_comparison.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[plot] Saved ranking comparison to {out_path}", flush=True)

    # Save merged table
    merged.to_csv(figdir / "joung_ranking_comparison.csv", index=False)

    return merged


def main():
    FIGDIR.mkdir(parents=True, exist_ok=True)
    PAPER_FIGDIR.mkdir(parents=True, exist_ok=True)

    # ---- Task 7: Batch Correction ----
    print("=" * 60)
    print("TASK 7: Harmony Batch Correction")
    print("=" * 60)

    adata = sc.read_h5ad(PERTURB_H5AD)
    print(f"[load] {adata.shape[0]} cells x {adata.shape[1]} genes", flush=True)

    # Save pre-correction UMAP coords
    umap_before = adata.obsm["X_umap"].copy()

    # Create a copy for "before" plotting
    adata_before = adata.copy()

    # Run Harmony
    adata = run_harmony(adata, batch_key="sample_id")

    # Plot comparison
    plot_batch_correction(adata_before, adata, FIGDIR)

    # Save corrected h5ad
    out_h5ad = ROOT / "results/tf_atlas/processed/perturb_combined_harmony.h5ad"
    adata.write(out_h5ad)
    print(f"[save] Harmony-corrected h5ad: {out_h5ad}", flush=True)

    # Copy figures for paper
    import shutil
    shutil.copy(FIGDIR / "harmony_before_after_sample.png",
                PAPER_FIGDIR / "fig7_harmony_batch_correction.png")

    # ---- Task 8: Joung et al. Ranking Comparison ----
    print()
    print("=" * 60)
    print("TASK 8: Comparison with Joung et al. Rankings")
    print("=" * 60)

    merged = compare_with_joung_rankings(DEG_SUMMARY, MMC2, FIGDIR)

    # Copy figure for paper
    shutil.copy(FIGDIR / "joung_ranking_comparison.png",
                PAPER_FIGDIR / "fig8_joung_comparison.png")

    print()
    print("=" * 60)
    print("DONE")
    print("=" * 60)


if __name__ == "__main__":
    main()
