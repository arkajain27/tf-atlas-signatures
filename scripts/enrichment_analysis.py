#!/usr/bin/env python3
"""
Functional enrichment analysis on DEG results from the TF Atlas pipeline.
Runs GO Biological Process and KEGG pathway enrichment via Enrichr,
plus preranked GSEA on the full ranked gene list.
Outputs per-perturbation CSVs, summary barplot, and dotplot.
"""

import argparse
import pathlib
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import gseapy as gp

warnings.filterwarnings("ignore", category=FutureWarning)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def load_deg_files(deg_dir: pathlib.Path, control_label: str) -> dict[str, pd.DataFrame]:
    """Load all deg_wilcoxon_*_vs_*.csv files from *deg_dir*.

    Returns a dict mapping perturbation name -> DataFrame.
    """
    pattern = f"deg_wilcoxon_*_vs_{control_label}.csv"
    files = sorted(deg_dir.glob(pattern))
    if not files:
        raise FileNotFoundError(
            f"[enrichment] No DEG files matching '{pattern}' in {deg_dir}"
        )

    dfs: dict[str, pd.DataFrame] = {}
    for f in files:
        # filename: deg_wilcoxon_<PERT>_vs_<CTRL>.csv
        stem = f.stem  # e.g. deg_wilcoxon_FOXA1_vs_GFP
        parts = stem.split("_vs_")
        pert_name = parts[0].replace("deg_wilcoxon_", "")
        df = pd.read_csv(f)
        dfs[pert_name] = df
        print(f"[load] {pert_name}: {len(df)} genes from {f.name}")

    print(f"[load] Loaded DEG tables for {len(dfs)} perturbations")
    return dfs


def filter_significant(df: pd.DataFrame, fdr_cutoff: float) -> pd.DataFrame:
    """Return rows with |logfoldchanges| > 1 and pvals_adj < fdr_cutoff."""
    mask = (df["logfoldchanges"].abs() > 1) & (df["pvals_adj"] < fdr_cutoff)
    return df.loc[mask].copy()


# ---------------------------------------------------------------------------
# Enrichr (ORA)
# ---------------------------------------------------------------------------

def run_enrichr(gene_list: list[str], gene_sets: list[str],
                outdir: pathlib.Path, label: str) -> pd.DataFrame | None:
    """Run Enrichr over-representation analysis for a single perturbation.

    Returns the combined results DataFrame or None on failure.
    """
    if len(gene_list) < 5:
        print(f"[enrichr] {label}: fewer than 5 DEGs -- skipping")
        return None

    try:
        enr = gp.enrichr(
            gene_list=gene_list,
            gene_sets=gene_sets,
            organism="human",
            outdir=None,
            no_plot=True,
        )
    except Exception as exc:
        print(f"[enrichr] {label}: API error -- {type(exc).__name__}: {exc}")
        return None

    res = enr.results.copy()
    res.insert(0, "perturbation", label)
    return res


# ---------------------------------------------------------------------------
# Preranked GSEA
# ---------------------------------------------------------------------------

def run_preranked(df: pd.DataFrame, gene_sets: list[str],
                  outdir: pathlib.Path, label: str) -> pd.DataFrame | None:
    """Run preranked GSEA on the full gene list ranked by logfoldchanges."""
    ranked = (
        df[["names", "logfoldchanges"]]
        .dropna()
        .drop_duplicates(subset="names")
        .sort_values("logfoldchanges", ascending=False)
    )
    if len(ranked) < 15:
        print(f"[gsea] {label}: too few genes ({len(ranked)}) -- skipping")
        return None

    try:
        pre = gp.prerank(
            rnk=ranked,
            gene_sets=gene_sets,
            outdir=None,
            no_plot=True,
            min_size=15,
            max_size=500,
            permutation_num=1000,
            seed=42,
            verbose=False,
        )
    except Exception as exc:
        print(f"[gsea] {label}: error -- {type(exc).__name__}: {exc}")
        return None

    res = pre.res2d.copy()
    res.insert(0, "perturbation", label)
    return res


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_summary_barplot(enrichr_df: pd.DataFrame, top_n: int,
                         outdir: pathlib.Path) -> None:
    """Horizontal barplot of top enriched terms across all perturbations."""
    if enrichr_df.empty:
        print("[plot] No enrichment results to plot (barplot)")
        return

    sig = enrichr_df[enrichr_df["Adjusted P-value"] < 0.05].copy()
    if sig.empty:
        print("[plot] No significant terms for barplot")
        return

    # Take the most frequently enriched terms
    term_counts = sig["Term"].value_counts().head(top_n)
    top_terms = term_counts.index.tolist()

    # For the barplot use the minimum adjusted p-value across perturbations
    plot_data = (
        sig[sig["Term"].isin(top_terms)]
        .groupby("Term")["Adjusted P-value"]
        .min()
        .reindex(top_terms)
    )
    plot_data = -np.log10(plot_data)

    fig, ax = plt.subplots(figsize=(8, max(4, 0.35 * len(top_terms))))
    ax.barh(range(len(plot_data)), plot_data.values, color="steelblue", edgecolor="none")
    ax.set_yticks(range(len(plot_data)))
    ax.set_yticklabels(plot_data.index, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("-log10(adjusted p-value)")
    ax.set_title("Top Enriched Terms Across Perturbations")
    plt.tight_layout()

    path = outdir / "enrichment_summary_barplot.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[plot] Saved barplot: {path}")


def plot_dotplot(enrichr_df: pd.DataFrame, top_n: int,
                 outdir: pathlib.Path) -> None:
    """Dotplot of enrichment results: x = perturbation, y = term,
    size = gene count, colour = -log10(adj p-value)."""
    if enrichr_df.empty:
        print("[plot] No enrichment results to plot (dotplot)")
        return

    sig = enrichr_df[enrichr_df["Adjusted P-value"] < 0.05].copy()
    if sig.empty:
        print("[plot] No significant terms for dotplot")
        return

    # Pick top terms by frequency
    top_terms = sig["Term"].value_counts().head(top_n).index.tolist()
    sub = sig[sig["Term"].isin(top_terms)].copy()

    # Parse gene count from Overlap column (e.g. "5/300")
    sub["Gene_count"] = sub["Overlap"].apply(lambda x: int(str(x).split("/")[0]))
    sub["neg_log10_padj"] = -np.log10(sub["Adjusted P-value"].clip(lower=1e-300))

    perturbations = sorted(sub["perturbation"].unique())
    term_order = top_terms[::-1]  # invert for bottom-to-top

    pert_idx = {p: i for i, p in enumerate(perturbations)}
    term_idx = {t: i for i, t in enumerate(term_order)}

    fig, ax = plt.subplots(figsize=(max(6, 0.8 * len(perturbations)),
                                     max(5, 0.35 * len(term_order))))
    scatter = ax.scatter(
        sub["perturbation"].map(pert_idx),
        sub["Term"].map(term_idx),
        s=sub["Gene_count"] * 10,
        c=sub["neg_log10_padj"],
        cmap="Reds",
        edgecolors="grey",
        linewidths=0.5,
        alpha=0.85,
    )

    ax.set_xticks(range(len(perturbations)))
    ax.set_xticklabels(perturbations, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(term_order)))
    ax.set_yticklabels(term_order, fontsize=8)
    ax.set_title("Enrichment Dotplot")

    cbar = plt.colorbar(scatter, ax=ax, shrink=0.6, pad=0.02)
    cbar.set_label("-log10(adj p-value)", fontsize=8)

    # Legend for dot sizes
    handles = []
    for size_val in [5, 15, 30]:
        handles.append(
            ax.scatter([], [], s=size_val * 10, c="grey", alpha=0.6,
                       label=f"{size_val} genes")
        )
    ax.legend(handles=handles, title="Gene count", loc="upper left",
              bbox_to_anchor=(1.15, 1.0), fontsize=7, title_fontsize=8)

    plt.tight_layout()
    path = outdir / "enrichment_dotplot.png"
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"[plot] Saved dotplot: {path}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main(deg_dir: pathlib.Path, outdir: pathlib.Path, control_label: str,
         gene_sets: list[str], fdr_cutoff: float, top_n: int,
         skip_gsea: bool = False) -> None:
    outdir.mkdir(parents=True, exist_ok=True)

    # 1. Load DEG CSVs
    deg_dict = load_deg_files(deg_dir, control_label)

    all_enrichr: list[pd.DataFrame] = []
    all_gsea: list[pd.DataFrame] = []

    for pert, df in deg_dict.items():
        print(f"\n{'='*60}")
        print(f"[enrichment] Perturbation: {pert}")
        print(f"{'='*60}")

        # 2. Filter significant DEGs
        sig_df = filter_significant(df, fdr_cutoff)
        up_genes = sig_df.loc[sig_df["logfoldchanges"] > 0, "names"].tolist()
        down_genes = sig_df.loc[sig_df["logfoldchanges"] < 0, "names"].tolist()
        all_sig_genes = sig_df["names"].tolist()
        print(f"[filter] {len(all_sig_genes)} significant DEGs "
              f"({len(up_genes)} up, {len(down_genes)} down)")

        # 3. Enrichr ORA
        enr_res = run_enrichr(all_sig_genes, gene_sets, outdir, pert)
        if enr_res is not None and not enr_res.empty:
            csv_path = outdir / f"enrichr_{pert}.csv"
            enr_res.to_csv(csv_path, index=False)
            print(f"[enrichr] Saved {len(enr_res)} terms -> {csv_path.name}")
            all_enrichr.append(enr_res)

        # 4. Preranked GSEA
        if skip_gsea:
            print("[gsea] Skipped (input DEG tables are pre-filtered)")
        else:
            gsea_res = run_preranked(df, gene_sets, outdir, pert)
            if gsea_res is not None and not gsea_res.empty:
                csv_path = outdir / f"gsea_preranked_{pert}.csv"
                gsea_res.to_csv(csv_path, index=False)
                print(f"[gsea] Saved {len(gsea_res)} terms -> {csv_path.name}")
                all_gsea.append(gsea_res)

    # 5. Combined tables
    if all_enrichr:
        combined_enrichr = pd.concat(all_enrichr, ignore_index=True)
        combined_enrichr.to_csv(outdir / "enrichr_all_perturbations.csv", index=False)
        print(f"\n[save] Combined Enrichr table: {len(combined_enrichr)} rows")
    else:
        combined_enrichr = pd.DataFrame()
        print("\n[warn] No Enrichr results to combine")

    if all_gsea:
        combined_gsea = pd.concat(all_gsea, ignore_index=True)
        combined_gsea.to_csv(outdir / "gsea_preranked_all_perturbations.csv", index=False)
        print(f"[save] Combined GSEA table: {len(combined_gsea)} rows")
    else:
        print("[warn] No GSEA results to combine")

    # 6. Summary barplot
    plot_summary_barplot(combined_enrichr, top_n, outdir)

    # 7. Dotplot
    plot_dotplot(combined_enrichr, top_n, outdir)

    print(f"\n[done] Enrichment analysis complete. Results in {outdir}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description="Functional enrichment analysis on TF Atlas DEG results"
    )
    ap.add_argument(
        "--deg-dir", required=True,
        help="Directory containing DEG CSVs from deg_analysis.py",
    )
    ap.add_argument(
        "--outdir", default="results/tf_atlas/enrichment",
        help="Output directory for enrichment results (default: results/tf_atlas/enrichment)",
    )
    ap.add_argument(
        "--control-label", default="GFP",
        help="Control label used in DEG filenames (default: GFP)",
    )
    ap.add_argument(
        "--gene-sets",
        default="GO_Biological_Process_2023,KEGG_2021_Human",
        help="Comma-separated Enrichr gene set libraries "
             "(default: GO_Biological_Process_2023,KEGG_2021_Human)",
    )
    ap.add_argument(
        "--fdr-cutoff", type=float, default=0.05,
        help="FDR threshold for filtering significant DEGs (default: 0.05)",
    )
    ap.add_argument(
        "--top-n", type=int, default=20,
        help="Number of top terms to plot (default: 20)",
    )
    ap.add_argument(
        "--skip-gsea", action="store_true",
        help="Skip preranked GSEA (use when DEG inputs are pre-filtered lists)",
    )
    args = ap.parse_args()

    main(
        deg_dir=pathlib.Path(args.deg_dir),
        outdir=pathlib.Path(args.outdir),
        control_label=args.control_label,
        gene_sets=[s.strip() for s in args.gene_sets.split(",")],
        fdr_cutoff=args.fdr_cutoff,
        top_n=args.top_n,
        skip_gsea=args.skip_gsea,
    )
