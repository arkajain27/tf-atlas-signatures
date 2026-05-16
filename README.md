# TF Atlas Signatures

Companion repository for the arXiv paper [Re-analysis of the Human Transcription Factor Atlas Recovers TF-Specific Signatures from Pooled Single-Cell Screens with Missing Controls](https://arxiv.org/abs/2604.02511).

This repository contains a reproducible Python/Scanpy pipeline for re-analyzing the Human Transcription Factor Atlas (GSE216481; Joung et al., Cell 2023): quality control, MORF barcode demultiplexing, per-TF differential expression, background subtraction, functional enrichment, and manuscript figures/tables.

**Repository:** https://github.com/arkajain27/tf-atlas-signatures

## Repository Structure

```
paper/                  # Manuscript source, figures, references, supplementary tables
scripts/                # Reproducible TF Atlas analysis pipeline
source_materials/       # Original study supplementary tables used by the pipeline
docs/                   # Pipeline guide and full project manual
data/                   # Downloaded GEO inputs; not committed
results/                # Generated analysis outputs; not committed
```

## Quick Start

```bash
# Setup
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Run the full pipeline (downloads ~18 GB, takes several hours)
bash scripts/setup_and_run.sh
```

See [docs/pipeline_guide.md](docs/pipeline_guide.md) for step-by-step instructions and [docs/tf_atlas_manual.md](docs/tf_atlas_manual.md) for the full project manual.

## Data

The raw single-cell data are downloaded from GEO accession [GSE216481](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE216481) by `scripts/download_gse216481.py`. Large downloaded inputs and generated `.h5ad` outputs are intentionally excluded from Git.

The `source_materials/` directory contains supplementary tables from the original Joung et al. study that are used for barcode metadata and comparison with published rankings.

## Key Outputs

Running the pipeline generates:

- per-sample processed AnnData files under `results/tf_atlas/processed/per_sample/`
- combined and demultiplexed AnnData objects under `results/tf_atlas/processed/`
- differential-expression tables under `results/tf_atlas/deg/` and `results/tf_atlas/deg_per_tf/`
- functional-enrichment tables under `results/tf_atlas/enrichment/` and `results/tf_atlas/enrichment_per_tf/`
- manuscript figures and supplementary summary tables under `paper/`

## Manuscript

The LaTeX manuscript source is in [paper/tf_atlas_analysis.tex](paper/tf_atlas_analysis.tex). To rebuild the manuscript and arXiv source bundle after edits:

```bash
bash scripts/package_arxiv_submission.sh
```

The generated PDF, arXiv source directory, and arXiv tarball are build artifacts and are ignored by Git.

## Citation

```bibtex
@misc{jain2026tfatlassignatures,
  title = {Re-analysis of the Human Transcription Factor Atlas Recovers TF-Specific Signatures from Pooled Single-Cell Screens with Missing Controls},
  author = {Jain, Arka and Sharma, Umesh},
  year = {2026},
  eprint = {2604.02511},
  archivePrefix = {arXiv},
  primaryClass = {cs.LG},
  url = {https://arxiv.org/abs/2604.02511}
}
```

## Authors

- Arka Jain (arkajain27@gmail.com)
- Umesh Sharma, MD, MBA (sharma.umesh@mayo.edu), Mayo Clinic
