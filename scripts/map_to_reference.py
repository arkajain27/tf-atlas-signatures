#!/usr/bin/env python3
"""
Map TF Atlas cells to a reference atlas (e.g., GSE156793) using Scanpy ingest or Harmony/BBKNN.
Current default uses `sc.tl.ingest` on shared HVGs; adjust as needed for batch correction.
"""

import argparse
import pathlib
import scanpy as sc


def map_ingest(query_path: pathlib.Path, ref_path: pathlib.Path, output_path: pathlib.Path,
               figdir: pathlib.Path, groupby: str = "ref_celltype") -> None:
    figdir.mkdir(parents=True, exist_ok=True)
    sc.settings.figdir = str(figdir)

    print(f"[load ref] {ref_path}")
    ref = sc.read_h5ad(ref_path)
    print(f"[load query] {query_path}")
    q = sc.read_h5ad(query_path)

    # Ensure overlapping genes
    shared = ref.var_names.intersection(q.var_names)
    ref = ref[:, shared].copy()
    q = q[:, shared].copy()

    # Recompute PCA/graph on ref if missing
    if 'X_pca' not in ref.obsm:
        sc.pp.scale(ref, max_value=10)
        sc.tl.pca(ref, n_comps=50)
        sc.pp.neighbors(ref, n_neighbors=10, n_pcs=50)

    sc.tl.umap(ref)
    sc.tl.ingest(q, ref, obs='leiden')  # transfers Leiden and embeddings
    sc.tl.ingest(q, ref, obs=groupby)   # transfers cell-type labels

    # UMAP plot colored by transferred label
    sc.pl.umap(q, color=[groupby], save="_mapped_reference_label.png")
    sc.pl.umap(q, color=['leiden'], save="_mapped_leiden.png")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"[write] {output_path}")
    q.write(output_path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--query", required=True, help="Query h5ad (preprocessed TF Atlas)")
    ap.add_argument("--reference", required=True, help="Reference h5ad (e.g., fetal atlas)")
    ap.add_argument("--output", required=True, help="Output mapped h5ad")
    ap.add_argument("--figdir", default="figures/tf_atlas", help="Figure directory")
    ap.add_argument("--groupby", default="ref_celltype", help="Reference label key to transfer")
    args = ap.parse_args()

    map_ingest(
        pathlib.Path(args.query),
        pathlib.Path(args.reference),
        pathlib.Path(args.output),
        pathlib.Path(args.figdir),
        groupby=args.groupby,
    )
