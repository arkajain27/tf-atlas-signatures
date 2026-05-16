#!/usr/bin/env python3
"""
Consolidate per-sample processed h5ad files into a single combined AnnData.
- Reads all *_processed.h5ad files from an input directory
- Concatenates with inner or outer join on genes
- Adds sample_id to obs
- Re-runs PCA, neighbors, UMAP, Leiden on the combined object
- Saves combined UMAP figures colored by sample_id and leiden cluster
- Writes combined processed h5ad
"""

import argparse
import pathlib
from typing import List

import anndata as ad
import scanpy as sc
import scipy.sparse as sp


def load_samples(input_dir: pathlib.Path) -> List[ad.AnnData]:
    """Load all *_processed.h5ad files from input_dir, tagging each with sample_id."""
    h5ad_files = sorted(input_dir.glob("*_processed.h5ad"))
    if not h5ad_files:
        raise FileNotFoundError(f"No *_processed.h5ad files found in {input_dir}")

    adatas = []
    for fpath in h5ad_files:
        sample_id = fpath.stem.replace("_processed", "")
        print(f"[load] {fpath.name}  (sample_id={sample_id})", flush=True)
        adata = sc.read_h5ad(fpath)
        adata.obs["sample_id"] = sample_id
        # Ensure X is sparse to keep memory usage low
        if not sp.issparse(adata.X):
            print(f"[sparse] converting {sample_id} X to csr_matrix", flush=True)
            adata.X = sp.csr_matrix(adata.X)
        adatas.append(adata)

    return adatas


def consolidate(input_dir: pathlib.Path, output_path: pathlib.Path, figdir: pathlib.Path,
                join: str = "inner", n_pcs: int = 50, leiden_res: float = 1.0) -> None:
    sc.settings.figdir = str(figdir)
    figdir.mkdir(parents=True, exist_ok=True)
    sc.settings.verbosity = 2

    # ---- Load & concatenate ------------------------------------------------
    adatas = load_samples(input_dir)
    print(f"[concat] {len(adatas)} samples, join={join}", flush=True)
    combined = ad.concat(adatas, join=join, label="sample_id",
                         keys=[a.obs["sample_id"].iloc[0] for a in adatas],
                         merge="same", index_unique="-")
    # Free per-sample objects
    del adatas
    print(f"[concat] combined shape: {combined.shape}", flush=True)

    # Ensure sparse after concat
    if not sp.issparse(combined.X):
        print("[sparse] converting combined X to csr_matrix", flush=True)
        combined.X = sp.csr_matrix(combined.X)

    # ---- Re-run dimensionality reduction & clustering ----------------------
    # Scale (keep sparse by skipping zero-centering)
    print(f"[pca] scale(zero_center=False) + pca(n_pcs={n_pcs})", flush=True)
    sc.pp.scale(combined, max_value=10, zero_center=False)
    sc.tl.pca(combined, n_comps=n_pcs, svd_solver="arpack", zero_center=False)

    print(f"[graph] neighbors/umap/leiden(res={leiden_res})", flush=True)
    sc.pp.neighbors(combined, n_neighbors=10, n_pcs=n_pcs)
    sc.tl.umap(combined)
    sc.tl.leiden(combined, resolution=leiden_res)

    # ---- Figures -----------------------------------------------------------
    print("[plot] UMAP by sample_id and leiden", flush=True)
    sc.pl.umap(combined, color=["sample_id"], save="_combined_sample_id.png")
    sc.pl.umap(combined, color=["leiden"], save="_combined_leiden.png")

    # ---- Save --------------------------------------------------------------
    print(f"[write] {output_path}", flush=True)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    combined.write(output_path)
    print(f"[done] {combined.shape[0]} cells x {combined.shape[1]} genes", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description="Merge per-sample processed h5ad files and re-cluster."
    )
    ap.add_argument("--input-dir", required=True,
                    help="Directory containing *_processed.h5ad files")
    ap.add_argument("--output", required=True,
                    help="Output path for combined h5ad")
    ap.add_argument("--figdir", default="results/tf_atlas/figures/combined",
                    help="Figure output directory")
    ap.add_argument("--join", choices=["inner", "outer"], default="inner",
                    help="Gene join strategy (default: inner)")
    ap.add_argument("--n-pcs", type=int, default=50,
                    help="Number of principal components")
    ap.add_argument("--leiden-res", type=float, default=1.0,
                    help="Leiden clustering resolution")
    args = ap.parse_args()

    consolidate(
        input_dir=pathlib.Path(args.input_dir),
        output_path=pathlib.Path(args.output),
        figdir=pathlib.Path(args.figdir),
        join=args.join,
        n_pcs=args.n_pcs,
        leiden_res=args.leiden_res,
    )
