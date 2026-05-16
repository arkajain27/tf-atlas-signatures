#!/usr/bin/env python3
"""
QC + preprocessing pipeline for TF Atlas h5ad input.
- Filters cells/genes
- Normalize to 10k, log1p
- HVGs (4k), scale, PCA(50)
- Neighbors, UMAP, Leiden (res=1.0)
- Preserves all genes in output; uses only HVGs for downstream analysis
- Writes processed h5ad and figures
"""

import argparse
import pathlib
import scanpy as sc


def run_pipeline(input_path: pathlib.Path, output_path: pathlib.Path, figdir: pathlib.Path,
                 min_genes: int = 200, max_mito: float = 10.0, n_top_hvgs: int = 4000,
                 n_pcs: int = 50, leiden_res: float = 1.0) -> None:
    sc.settings.figdir = str(figdir)
    figdir.mkdir(parents=True, exist_ok=True)
    sc.settings.verbosity = 2

    print(f"[load] {input_path}", flush=True)
    adata = sc.read_h5ad(input_path)

    # Basic QC annotations
    adata.var['mt'] = adata.var_names.str.upper().str.startswith('MT-')
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, inplace=True)

    # Filters
    print(f"[filter] genes>={min_genes}, mito%<{max_mito}", flush=True)
    adata = adata[adata.obs['n_genes_by_counts'] >= min_genes, :].copy()
    adata = adata[adata.obs['pct_counts_mt'] < max_mito, :].copy()
    sc.pp.filter_genes(adata, min_cells=3)

    # HVGs: run on raw counts (current `.X`) BEFORE normalization/log.
    # This avoids `seurat_v3` warnings about non-integers and avoids storing a large counts layer.
    # Keep hvg mask in adata.var['highly_variable'], but do NOT subset adata yet.
    print(f"[hvg] n_top={n_top_hvgs}", flush=True)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_hvgs, flavor='seurat_v3')
    hvg_mask = adata.var['highly_variable'].copy()

    # Normalize + log1p on full gene space so output preserves all genes.
    print("[norm] normalize_total + log1p", flush=True)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Create HVG-only subset for dimensionality reduction.
    adata_hvg = adata[:, hvg_mask].copy()

    # Scale, PCA
    # Important: zero-centering a sparse matrix densifies it (can explode memory).
    # Keep sparse by disabling zero-centering.
    print(f"[pca] scale(zero_center=False) + pca(n_pcs={n_pcs})", flush=True)
    sc.pp.scale(adata_hvg, max_value=10, zero_center=False)
    sc.tl.pca(adata_hvg, n_comps=n_pcs, svd_solver='arpack', zero_center=False)

    # Neighbors/UMAP/Leiden
    print(f"[graph] neighbors/umap/leiden(res={leiden_res})", flush=True)
    sc.pp.neighbors(adata_hvg, n_neighbors=10, n_pcs=n_pcs)
    sc.tl.umap(adata_hvg)
    sc.tl.leiden(adata_hvg, resolution=leiden_res)

    # Transfer results back to full-gene adata
    print("[transfer] PCA, UMAP, Leiden, neighbors to full adata", flush=True)
    adata.obsm['X_pca'] = adata_hvg.obsm['X_pca']
    adata.obsm['X_umap'] = adata_hvg.obsm['X_umap']
    adata.obs['leiden'] = adata_hvg.obs['leiden']

    # Transfer neighbors-related obsp (distances, connectivities)
    if 'distances' in adata_hvg.obsp:
        adata.obsp['distances'] = adata_hvg.obsp['distances']
    if 'connectivities' in adata_hvg.obsp:
        adata.obsp['connectivities'] = adata_hvg.obsp['connectivities']

    # Transfer neighbors-related uns
    if 'neighbors' in adata_hvg.uns:
        adata.uns['neighbors'] = adata_hvg.uns['neighbors']
    if 'umap' in adata_hvg.uns:
        adata.uns['umap'] = adata_hvg.uns['umap']
    if 'leiden' in adata_hvg.uns:
        adata.uns['leiden'] = adata_hvg.uns['leiden']
    if 'pca' in adata_hvg.uns:
        adata.uns['pca'] = adata_hvg.uns['pca']

    # Figures
    sc.pl.pca_variance_ratio(adata, log=True, n_pcs=min(50, n_pcs), save="_variance_ratio.png")
    sc.pl.umap(adata, color=['leiden'], save="_leiden.png")

    print(f"[write] {output_path}", flush=True)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write(output_path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="Input h5ad")
    ap.add_argument("--output", required=True, help="Output processed h5ad")
    ap.add_argument("--figdir", default="figures/tf_atlas", help="Directory for figures")
    ap.add_argument("--min_genes", type=int, default=200)
    ap.add_argument("--max_mito", type=float, default=10.0)
    ap.add_argument("--n_top_hvgs", type=int, default=4000)
    ap.add_argument("--n_pcs", type=int, default=50)
    ap.add_argument("--leiden_res", type=float, default=1.0)
    args = ap.parse_args()

    run_pipeline(
        pathlib.Path(args.input),
        pathlib.Path(args.output),
        pathlib.Path(args.figdir),
        min_genes=args.min_genes,
        max_mito=args.max_mito,
        n_top_hvgs=args.n_top_hvgs,
        n_pcs=args.n_pcs,
        leiden_res=args.leiden_res,
    )
