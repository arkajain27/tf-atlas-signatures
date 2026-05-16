#!/usr/bin/env python3
"""Apply optional Harmony batch correction to a combined AnnData object.

This script keeps the existing matrix and metadata, computes Harmony-corrected
PC representation from sample batches, and re-runs neighbors/UMAP/Leiden from
that corrected embedding.
"""

from __future__ import annotations

import argparse
import pathlib

import numpy as np
import scanpy as sc


def run_harmony(adata, batch_key: str, n_pcs: int) -> None:
    try:
        import harmonypy
    except ImportError as exc:
        raise ImportError(
            "harmonypy is required for Harmony correction. Install with: pip install harmonypy"
        ) from exc

    if "X_pca" not in adata.obsm:
        print("[prep] X_pca not found, computing PCA first", flush=True)
        sc.pp.scale(adata, max_value=10, zero_center=False)
        sc.tl.pca(adata, n_comps=n_pcs, svd_solver="arpack", zero_center=False)

    pca = adata.obsm["X_pca"]
    pca = np.asarray(pca[:, :n_pcs])

    if batch_key not in adata.obs:
        raise KeyError(f"Batch key '{batch_key}' not found in adata.obs")

    print(f"[harmony] batch_key={batch_key}, n_pcs={n_pcs}", flush=True)
    ho = harmonypy.run_harmony(pca, adata.obs, batch_key)
    z = ho.Z_corr
    if z.shape[0] == n_pcs:
        z = z.T
    adata.obsm["X_pca_harmony"] = np.asarray(z)


def main(input_path: pathlib.Path, output_path: pathlib.Path, figdir: pathlib.Path,
         batch_key: str = "sample_id", n_pcs: int = 50, leiden_res: float = 1.0) -> None:
    print(f"[load] {input_path}", flush=True)
    adata = sc.read_h5ad(input_path)

    run_harmony(adata, batch_key=batch_key, n_pcs=n_pcs)

    print("[graph] neighbors/umap/leiden from X_pca_harmony", flush=True)
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=10)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=leiden_res)

    figdir.mkdir(parents=True, exist_ok=True)
    sc.settings.figdir = str(figdir)
    sc.pl.umap(adata, color=[batch_key], save="_harmony_batch.png")
    sc.pl.umap(adata, color=["leiden"], save="_harmony_leiden.png")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"[write] {output_path}", flush=True)
    adata.write(output_path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Apply Harmony correction to combined h5ad")
    ap.add_argument("--input", required=True, help="Input combined h5ad")
    ap.add_argument("--output", required=True, help="Output corrected h5ad")
    ap.add_argument("--figdir", default="results/tf_atlas/figures/combined")
    ap.add_argument("--batch-key", default="sample_id")
    ap.add_argument("--n-pcs", type=int, default=50)
    ap.add_argument("--leiden-res", type=float, default=1.0)
    args = ap.parse_args()

    main(
        input_path=pathlib.Path(args.input),
        output_path=pathlib.Path(args.output),
        figdir=pathlib.Path(args.figdir),
        batch_key=args.batch_key,
        n_pcs=args.n_pcs,
        leiden_res=args.leiden_res,
    )
