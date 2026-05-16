#!/usr/bin/env python3
"""Build an AnnData `.h5ad` from GSE216481 per-sample 10x MTX triples.

The extracted GEO RAW tar for GSE216481 contains many files like:
  <sample>_barcodes.tsv.gz
  <sample>_features.tsv.gz   (or <sample>_genes.tsv.gz for older 10x)
  <sample>_matrix.mtx.gz

This script:
- detects sample prefixes from `*_matrix.mtx.gz`
- reads each MTX triple into an AnnData object
- (optionally) concatenates across samples

Notes
- Default join is `inner` (gene intersection) to reduce memory.
- For large datasets, consider writing per-sample `.h5ad` first and only
  concatenating once you're confident it fits your machine.

Example:
    python3 scripts/build_tf_atlas_h5ad_from_mtx.py \
        --input-dir data/tf_atlas/raw/extracted \
        --per-sample-outdir data/tf_atlas/raw/h5ad_per_sample \
        --combined-output data/tf_atlas/raw/tf_atlas_raw_inner.h5ad
"""

from __future__ import annotations

import argparse
import gzip
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse


@dataclass(frozen=True)
class SampleFiles:
    prefix: str
    matrix_mtx_gz: Path
    barcodes_tsv_gz: Path
    features_tsv_gz: Path


_MATRIX_SUFFIX = "_matrix.mtx.gz"
_BARCODES_SUFFIX = "_barcodes.tsv.gz"
_FEATURES_SUFFIX = "_features.tsv.gz"
_GENES_SUFFIX = "_genes.tsv.gz"  # older 10x


def _read_tsv_gz(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt") as f:
        return pd.read_csv(f, sep="\t", header=None)


def _read_mtx_gz(path: Path) -> scipy.sparse.spmatrix:
    # mmread accepts file-like; gzip gives a text/binary stream.
    with gzip.open(path, "rb") as f:
        m = scipy.io.mmread(f)
    return m.tocsr() if scipy.sparse.issparse(m) else scipy.sparse.csr_matrix(m)


def discover_samples(input_dir: Path) -> list[SampleFiles]:
    matrices = sorted(input_dir.glob(f"*{_MATRIX_SUFFIX}"))
    samples: list[SampleFiles] = []

    for mtx in matrices:
        prefix = mtx.name[: -len(_MATRIX_SUFFIX)]
        barcodes = input_dir / f"{prefix}{_BARCODES_SUFFIX}"
        features = input_dir / f"{prefix}{_FEATURES_SUFFIX}"
        genes = input_dir / f"{prefix}{_GENES_SUFFIX}"

        if not barcodes.exists():
            raise FileNotFoundError(f"Missing barcodes for {prefix}: {barcodes}")
        if features.exists():
            feat = features
        elif genes.exists():
            feat = genes
        else:
            raise FileNotFoundError(
                f"Missing features/genes for {prefix}: tried {features} and {genes}"
            )

        samples.append(
            SampleFiles(
                prefix=prefix,
                matrix_mtx_gz=mtx,
                barcodes_tsv_gz=barcodes,
                features_tsv_gz=feat,
            )
        )

    if not samples:
        raise FileNotFoundError(
            f"No samples found in {input_dir} (expected files matching '*{_MATRIX_SUFFIX}')"
        )

    return samples


_gsm_re = re.compile(r"^(GSM\d+)(?:_|$)")


def _parse_gsm(prefix: str) -> Optional[str]:
    m = _gsm_re.match(prefix)
    return m.group(1) if m else None


def read_sample(sample: SampleFiles) -> ad.AnnData:
    barcodes_df = _read_tsv_gz(sample.barcodes_tsv_gz)
    if barcodes_df.shape[1] < 1:
        raise ValueError(f"Unexpected barcodes format: {sample.barcodes_tsv_gz}")
    barcodes = barcodes_df.iloc[:, 0].astype(str).to_numpy()

    feat_df = _read_tsv_gz(sample.features_tsv_gz)
    if feat_df.shape[1] < 2:
        raise ValueError(f"Unexpected features/genes format: {sample.features_tsv_gz}")

    gene_ids = feat_df.iloc[:, 0].astype(str).to_numpy()
    gene_names = feat_df.iloc[:, 1].astype(str).to_numpy()

    mtx = _read_mtx_gz(sample.matrix_mtx_gz)

    # 10x MTX is genes x cells; AnnData expects cells x genes.
    if mtx.shape[0] == len(gene_names) and mtx.shape[1] == len(barcodes):
        x = mtx.T.tocsr()
    elif mtx.shape[1] == len(gene_names) and mtx.shape[0] == len(barcodes):
        # already cells x genes
        x = mtx.tocsr()
    else:
        raise ValueError(
            "Matrix dimensions don't match features/barcodes for "
            f"{sample.prefix}: mtx={mtx.shape}, genes={len(gene_names)}, barcodes={len(barcodes)}"
        )

    obs_names = pd.Index([f"{bc}-{sample.prefix}" for bc in barcodes], name="cell")
    var_names = pd.Index(gene_names, name="gene")

    adata = ad.AnnData(X=x, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
    adata.var["gene_id"] = gene_ids
    if feat_df.shape[1] >= 3:
        adata.var["feature_type"] = feat_df.iloc[:, 2].astype(str).to_numpy()

    adata.obs["sample_id"] = sample.prefix
    gsm = _parse_gsm(sample.prefix)
    if gsm is not None:
        adata.obs["gsm"] = gsm

    adata.var_names_make_unique()
    return adata


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", required=True, help="Directory containing extracted *_matrix.mtx.gz files")
    ap.add_argument("--per-sample-outdir", default=None, help="If set, write one .h5ad per sample into this dir")
    ap.add_argument("--combined-output", default=None, help="If set, also write a concatenated .h5ad to this path")
    ap.add_argument("--join", choices=["inner", "outer"], default="inner", help="How to combine genes across samples")
    ap.add_argument("--max-samples", type=int, default=None, help="Optional cap for quick testing")
    ap.add_argument(
        "--only-prefix",
        action="append",
        default=None,
        help=(
            "Process only the given sample prefix (repeatable). "
            "Example: --only-prefix GSM1234567_sampleA"
        ),
    )
    args = ap.parse_args()

    input_dir = Path(args.input_dir)
    per_sample_outdir = Path(args.per_sample_outdir) if args.per_sample_outdir else None
    combined_output = Path(args.combined_output) if args.combined_output else None

    samples = discover_samples(input_dir)

    if args.only_prefix:
        wanted = set(args.only_prefix)
        samples = [s for s in samples if s.prefix in wanted]
        if not samples:
            raise FileNotFoundError(
                "No matching samples for --only-prefix. "
                f"Wanted={sorted(wanted)}, input_dir={input_dir}"
            )

    if args.max_samples is not None:
        samples = samples[: args.max_samples]

    print(f"[discover] samples={len(samples)} in {input_dir}")

    adatas: list[ad.AnnData] = []
    for i, s in enumerate(samples, start=1):
        print(f"[read {i}/{len(samples)}] {s.prefix}")
        a = read_sample(s)

        if per_sample_outdir is not None:
            per_sample_outdir.mkdir(parents=True, exist_ok=True)
            out = per_sample_outdir / f"{s.prefix}.h5ad"
            print(f"[write] {out}")
            a.write(out)

        adatas.append(a)

    if combined_output is not None:
        print(f"[concat] join={args.join}")
        combined = ad.concat(
            adatas,
            join=args.join,
            merge="first",
            label="sample_id",
            index_unique=None,
        )
        combined_output.parent.mkdir(parents=True, exist_ok=True)
        print(f"[write] {combined_output}")
        combined.write(combined_output)


if __name__ == "__main__":
    main()
