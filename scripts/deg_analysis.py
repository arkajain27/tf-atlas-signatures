#!/usr/bin/env python3
"""
Per-perturbation differential expression vs control using Scanpy rank_genes_groups.
Outputs CSVs and volcano plots; supports Wilcoxon and t-test.
"""

import argparse
import pathlib
import pandas as pd
import scanpy as sc


def run_deg(adata, group_key: str, control_label: str, outdir: pathlib.Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)

    methods = ["wilcoxon", "t-test"]
    for method in methods:
        key = f"rank_genes_{method.replace('-', '')}"
        print(f"[deg] method={method} key={key}")
        sc.tl.rank_genes_groups(
            adata,
            groupby=group_key,
            reference=control_label,
            method=method,
            key_added=key,
        )
        # Save full table per group (skip the control/reference group)
        groups = [g for g in adata.obs[group_key].unique() if g != control_label]
        for group in groups:
            df = sc.get.rank_genes_groups_df(adata, group=group, key=key)
            df.to_csv(outdir / f"deg_{method}_{group}_vs_{control_label}.csv", index=False)

    # Example volcano for first method
    key = "rank_genes_wilcoxon"
    groups = sorted(g for g in adata.obs[group_key].unique() if g != control_label)
    first_group = groups[0]
    df = sc.get.rank_genes_groups_df(adata, group=first_group, key=key)
    fig = sc.pl.rank_genes_groups(adata, groups=[first_group], key=key, n_genes=20,
                                   show=False)
    import matplotlib.pyplot as plt
    plt.savefig(outdir / f"rank_genes_top20_{first_group}.png", dpi=150, bbox_inches="tight")
    plt.close()


def main(input_path: pathlib.Path, group_key: str, control_label: str, outdir: pathlib.Path) -> None:
    print(f"[load] {input_path}")
    adata = sc.read_h5ad(input_path)
    run_deg(adata, group_key, control_label, outdir)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="Input h5ad (processed/mapped)")
    ap.add_argument("--group_key", default="TF_ORF", help="Observation column defining perturbation groups")
    ap.add_argument("--control_label", default="GFP", help="Control label to compare against")
    ap.add_argument("--outdir", default="results/tf_atlas/deg", help="Output directory for CSVs/plots")
    args = ap.parse_args()

    main(pathlib.Path(args.input), args.group_key, args.control_label, pathlib.Path(args.outdir))
