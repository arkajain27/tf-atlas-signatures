# TF Atlas Re-Analysis: A Comprehensive Manual

**Project:** Systematic Re-analysis of the Human Transcription Factor Atlas
**Authors:** Arka Jain, Umesh Sharma, MD, MBA
**Affiliation:** Mayo Clinic
**Dataset:** GSE216481 (Joung et al., Cell 2023)
**Repository:** [github.com/arkajain27/tf-atlas-signatures](https://github.com/arkajain27/tf-atlas-signatures)

---

## Table of Contents

1. [Project Overview and Motivation](#1-project-overview-and-motivation)
2. [Dataset Description](#2-dataset-description)
3. [Environment Setup](#3-environment-setup)
4. [Data Acquisition](#4-data-acquisition)
5. [Per-Sample Quality Control and Preprocessing](#5-per-sample-quality-control-and-preprocessing)
6. [Sample Consolidation](#6-sample-consolidation)
7. [MORF Barcode Demultiplexing](#7-morf-barcode-demultiplexing)
8. [Differential Expression Analysis](#8-differential-expression-analysis)
9. [Functional Enrichment Analysis](#9-functional-enrichment-analysis)
10. [Batch Effects Assessment](#10-batch-effects-assessment)
11. [Validation Against Published Rankings](#11-validation-against-published-rankings)
12. [Paper Generation](#12-paper-generation)
13. [Issues Encountered and Fixes](#13-issues-encountered-and-fixes)
14. [Key Findings](#14-key-findings)
15. [File Reference](#15-file-reference)
16. [Reproducing the Analysis](#16-reproducing-the-analysis)

---

## 1. Project Overview and Motivation

### The Idea

Transcription factors (TFs) are master regulators of gene expression that determine cell identity, but only a fraction of the ~1,600 human TFs have been functionally characterized. Joung et al. (Cell, 2023) created the largest TF perturbation atlas to date by overexpressing 3,550 TF open reading frames (ORFs) in human embryoid bodies and profiling them with single-cell RNA sequencing. Their deposited dataset (GSE216481) contains 30 samples totaling over 250,000 cells.

While the original paper focused on ranking TFs by their ability to induce cell fate changes, the raw data offers much richer opportunities. Our goal was to:

1. Build a fully reproducible, automated pipeline to process this dataset from scratch
2. Demultiplex the pooled screen to identify which TF each cell received
3. Perform per-TF differential expression to characterize individual TF transcriptional programs
4. Identify pathway enrichments linking TFs to biological functions
5. Validate our findings against the original published rankings
6. Package everything as an arXiv-ready paper

The central punchline of the re-analysis is that the deposited atlas can still yield validated TF-specific transcriptional programs despite missing in-pool GFP/mCherry controls, provided that EB cells are used as an external baseline and shared artifacts are removed by background subtraction.

### Timeline and Effort

| Phase | Description | Approximate Time |
|-------|-------------|-----------------|
| Data download | 18 GB tar from GEO | ~2-3 hours (bandwidth-dependent) |
| Extraction | Untar 30 sample triples | ~15 minutes |
| Per-sample QC | 30 samples through full pipeline | ~3-4 hours total |
| Consolidation | Merge + re-cluster 254K cells | ~20 minutes |
| Condition-level DE | 9 conditions vs EB | ~10 minutes |
| Condition-level enrichment | ORA + GSEA for 9 conditions | ~30 minutes |
| MORF demux | Barcode mapping for 77K cells | ~2 minutes |
| Per-TF DE | 61 TFs one-vs-rest | ~15 minutes |
| Per-TF enrichment | ORA for 61 TFs (GSEA skipped for pre-filtered EB-specific DEG lists) | ~15 minutes |
| Batch correction | Harmony integration | ~2 minutes |
| Joung comparison | Ranking correlation | ~1 minute |
| Paper writing + compilation | LaTeX, figures, supplementary | ~1 hour |
| **Total** | **End-to-end** | **~8-10 hours** |

---

## 2. Dataset Description

### Source

- **GEO Accession:** GSE216481
- **Paper:** Joung et al., "A transcription factor atlas of directed differentiation," Cell 186, 209-229 (2023)
- **Raw data:** `GSE216481_RAW.tar` (~18 GB)
- **Supplementary:** `source_materials/mmc2.xlsx` contains the MORF library barcodes (Table S1A) and TF rankings (Table S1B)

### Full GEO Deposit (281 samples across multiple assay types)

The GEO page for GSE216481 lists 281 samples, but these span many different assay types — not just scRNA-seq. Only 30 of the 281 are 10x Chromium scRNA-seq samples, which are the focus of our analysis:

| Category | Samples | GSM range | In our analysis? |
|----------|---------|-----------|-----------------|
| **scRNA-seq (10x Chromium)** | **30** | GSM6674255–58, GSM6674380–85, GSM6681039–46, GSM6681072–83 | **Yes** |
| SHAREseq (combined ATAC+RNA) | 64 | GSM6704388–99, GSM6706673–76, GSM6719946–93 | No (TFmaps/CSVs in tar) |
| Bulk RNA-seq | 62 | GSM6674615–76 | No (CSVs in tar) |
| Lentiviral/Media screens | 44 | GSM6756562–605 | No |
| ATAC-seq | 16 | GSM6706641–56 | No |
| Paired bulk RNA-seq (ATAC context) | 16 | GSM6706657–72 | No (CSVs in tar) |
| Flow-FISH | 12 | GSM6749070–81 | No |
| Reporter assay | 12 | GSM6752548–59 | No |
| Cardiomyocyte differentiation | 12 | GSM6762214–25 | No |
| ChIP-seq | 8 | GSM6674597–604 | No |
| Astrocyte differentiation | 4 | GSM6766861–64 | No |
| **Total** | **281** | | |

The `GSE216481_RAW.tar` contains 167 files covering 107 of these GSM accessions. The remaining 174 GSMs have their data deposited separately (as FASTQ in SRA or as individual GEO supplementary files). All 30 scRNA-seq samples are present in the tar — nothing is missing from our scRNA-seq analysis.

### scRNA-seq Sample Composition (30 samples)

| Category | Samples | Description |
|----------|---------|-------------|
| Pooled MORF screen | perturb_S1 through S8 | 8 replicates, each containing ~9,500 cells with individual TF ORFs |
| TFv2d56 library | 4w_S1, 4w_S2, 8w_S1, 8w_S2 | Library screens at 4-week and 8-week timepoints |
| Differentiation screen | DS_S1, DS_S2 | Differentiation screen samples |
| Embryoid body control | EB_S1, EB_S2 | Untransfected embryoid body controls |
| Individual TF overexpression | ASCL1_S1/S2, EOMES_S1/S2, GW_S1/S2, NFIB_S1/S2, PAX6_S1/S2, RFX4_S1/S2 | Dedicated overexpression of 6 individual TFs (2 replicates each) |

**Detailed sample list with GSM accessions:**

| # | Sample prefix | Condition | Replicates |
|---|--------------|-----------|------------|
| 1–2 | `GSM6674255/56_191108_TFv2d56_4w` | TFv2d56 4-week timepoint | S1, S2 |
| 3–4 | `GSM6674257/58_191108_TFv2d56_8w` | TFv2d56 8-week timepoint | S1, S2 |
| 5–6 | `GSM6674380/81_200209_DS` | DS (control — direct staining) | S1, S2 |
| 7–8 | `GSM6674382/83_200209_EB` | EB (control — embryoid body) | S1, S2 |
| 9–10 | `GSM6674384/85_200209_RFX4` | RFX4 overexpression (batch 200209) | S1, S2 |
| 11–18 | `GSM6681039–46_180124_perturb` | Main perturbation screen (pooled CRISPR) | S1–S8 |
| 19–20 | `GSM6681072/73_180525_EOMES` | EOMES overexpression | S1, S2 |
| 21–22 | `GSM6681074/75_180525_GW` | GW (control — growth/withdrawal) | S1, S2 |
| 23–24 | `GSM6681076/77_180726_ASCL1` | ASCL1 overexpression | S1, S2 |
| 25–26 | `GSM6681078/79_180726_NFIB` | NFIB overexpression | S1, S2 |
| 27–28 | `GSM6681080/81_180726_PAX6` | PAX6 overexpression | S1, S2 |
| 29–30 | `GSM6681082/83_180726_RFX4` | RFX4 overexpression (batch 180726) | S1, S2 |

### Raw Data Format (10x Chromium)

Each sample has three files:
- `{sample}_matrix.mtx.gz` - Sparse count matrix (genes x cells, Market Matrix format)
- `{sample}_barcodes.tsv.gz` - Cell barcodes (16-bp 10x droplet barcodes + `-1` suffix)
- `{sample}_genes.tsv.gz` or `{sample}_features.tsv.gz` - Gene IDs and names (Ensembl + symbol)

The older perturb samples use the 2-column `genes.tsv.gz` format; newer samples use the 3-column `features.tsv.gz` format with an additional "Gene Expression" feature type column.

### Critical Additional File: TFMap

The GEO deposit includes `GSM6681047_180124_TFmap.csv.gz` - a pre-computed mapping of 76,234 cell barcodes to their TF identities. This file was created by the original authors from separate barcode library sequencing (which was NOT deposited in GEO). Without this file, per-cell TF assignment from the gene expression data alone would be impossible because:

1. The MORF barcodes are 24-bp DNA sequences embedded in the ORF constructs
2. These barcodes are NOT present in the gene expression matrix (only standard genes with Ensembl IDs appear)
3. The barcode library sequencing reads were processed separately

---

## 3. Environment Setup

### Dependencies

The pipeline requires Python 3.10+ with the following packages:

```
scanpy>=1.10         # Core single-cell toolkit (QC, clustering, DE)
anndata>=0.10        # AnnData data structure for single-cell data
pertpy>=0.5.0        # Perturbation analysis extensions
gseapy>=1.1          # Gene set enrichment (Enrichr API + preranked GSEA)
harmonypy            # Harmony batch correction
bbknn                # Alternative batch correction (installed but not used)
numpy>=1.26          # Numerical computing
pandas>=2.1          # Data frames
scipy>=1.7.0         # Sparse matrices, statistics
matplotlib>=3.8      # Plotting backend
seaborn>=0.13        # Statistical visualization (heatmaps)
openpyxl             # Excel file reading (for mmc2.xlsx)
igraph               # Graph algorithms for Leiden clustering
leidenalg            # Leiden community detection
```

### Virtual Environment Creation

```bash
python3 -m venv .venv
.venv/bin/pip install --upgrade pip
.venv/bin/pip install -r requirements.txt
.venv/bin/pip install harmonypy bbknn  # Not in requirements.txt
```

The `scripts/setup_and_run.sh` script handles this automatically.

---

## 4. Data Acquisition

### Script: `scripts/download_gse216481.py`

**What it does:**
1. Constructs the GEO FTP URL: `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216481/suppl/GSE216481_RAW.tar`
2. Downloads using wget (with resume support via `-c`), curl, or urllib as fallback
3. Extracts the tar into `data/tf_atlas/raw/extracted/`
4. Verifies extraction by counting `*_matrix.mtx.gz` files

**Why the supplementary tar instead of individual samples?**
The GEO page for GSE216481 lists 281 "samples", but these include supplementary CSV files (TFmaps, combinatorial counts, RNA counts) alongside the actual scRNA-seq libraries. Rather than downloading 281 individual accessions one by one, we download the single `GSE216481_RAW.tar` supplementary file (~18 GB), which bundles everything into one archive. This is faster, simpler, and more reliable.

**What the tar contains (167 files):**
- **90 MTX triple files** — 30 scRNA-seq samples × 3 files each (matrix, barcodes, features)
- **77 supplementary CSVs** — TFmap files, combinatorial counts, RNA count matrices

**The 30 scRNA-seq samples:**

| # | Sample prefix | Condition | Replicates |
|---|--------------|-----------|------------|
| 1–2 | `GSM6674255/56_191108_TFv2d56_4w` | TFv2d56 4-week timepoint | S1, S2 |
| 3–4 | `GSM6674257/58_191108_TFv2d56_8w` | TFv2d56 8-week timepoint | S1, S2 |
| 5–6 | `GSM6674380/81_200209_DS` | DS (control — direct staining) | S1, S2 |
| 7–8 | `GSM6674382/83_200209_EB` | EB (control — embryoid body) | S1, S2 |
| 9–10 | `GSM6674384/85_200209_RFX4` | RFX4 overexpression (batch 200209) | S1, S2 |
| 11–18 | `GSM6681039–46_180124_perturb` | Main perturbation screen | S1–S8 |
| 19–20 | `GSM6681072/73_180525_EOMES` | EOMES overexpression | S1, S2 |
| 21–22 | `GSM6681074/75_180525_GW` | GW (control — growth/withdrawal) | S1, S2 |
| 23–24 | `GSM6681076/77_180726_ASCL1` | ASCL1 overexpression | S1, S2 |
| 25–26 | `GSM6681078/79_180726_NFIB` | NFIB overexpression | S1, S2 |
| 27–28 | `GSM6681080/81_180726_PAX6` | PAX6 overexpression | S1, S2 |
| 29–30 | `GSM6681082/83_180726_RFX4` | RFX4 overexpression (batch 180726) | S1, S2 |

Each condition has 2 biological replicates (S1, S2), except the main **perturb** screen which has 8. The 8 perturb samples are a pooled CRISPR screen where many TFs were overexpressed simultaneously; a separate TFmap file (`GSM6681047_180124_TFmap.csv.gz`) maps each cell barcode to its overexpressed TF identity. The other samples (ASCL1, EOMES, etc.) each contain a single TF overexpression and do not require demultiplexing. DS, EB, and GW serve as controls.

**What is an MTX triple?**
MTX stands for Matrix Market — a standard sparse matrix file format (`.mtx`). 10x Genomics uses it to store gene-by-cell count matrices in a compact, sparse representation (since most entries are zero in single-cell data).

The "MTX triple" refers to the three files 10x Genomics outputs together:
1. `matrix.mtx.gz` — the sparse counts (which gene, which cell, how many reads)
2. `barcodes.tsv.gz` — row labels (cell barcodes)
3. `features.tsv.gz` — column labels (gene IDs and names)

You need all three to reconstruct the full count matrix.

**Issues encountered:**
- The download is ~18 GB and can take hours on slow connections
- `urllib.request.urlretrieve` had no progress indicator for large files - we rewrote to show progress
- wget's `-c` flag enables resume if the connection drops mid-download

**Idempotency:** Skips download if tar already exists; skips extraction if MTX files already present.

---

## 5. Per-Sample Quality Control and Preprocessing

### Script: `scripts/qc_preprocess.py`

This is the workhorse script that processes each sample independently. Understanding each step is critical.

### Step 5.1: Load Raw Data

The `scripts/build_tf_atlas_h5ad_from_mtx.py` script first converts each sample's 10x MTX triples into an AnnData h5ad file:

```python
# Read compressed MTX (genes x cells)
mtx = scipy.io.mmread(gzip.open(matrix_path, "rb"))
# Transpose to cells x genes (AnnData convention)
X = mtx.T.tocsr()
# Create obs_names: "{barcode}-{sample_prefix}"
obs_names = [f"{bc}-{sample_prefix}" for bc in barcodes]
```

The obs_names format `AAACCTGAGATGGGTC-1-GSM6681039_180124_perturb_S1` is important - the first segment (before the first `-`) is the bare 10x barcode used for TF mapping later.

### Step 5.2: QC Metrics Calculation

```python
# Detect mitochondrial genes (start with "MT-" when uppercased)
adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
```

This adds to `obs`: `n_genes_by_counts`, `total_counts`, `pct_counts_mt`, etc.

### Step 5.3: Cell Filtering

```python
# Keep cells with: at least 200 genes AND less than 10% mitochondrial reads
sc.pp.filter_cells(adata, min_genes=200)
adata = adata[adata.obs["pct_counts_mt"] < 10.0].copy()
```

**Why these thresholds:**
- `min_genes=200`: Cells with fewer genes are likely empty droplets or dead cells. 200 is a standard 10x Chromium threshold.
- `max_mito=10%`: High mitochondrial content indicates dying/stressed cells whose cytoplasmic mRNA has leaked out. 10% is moderately stringent (some pipelines use 20%).

### Step 5.4: Gene Filtering

```python
sc.pp.filter_genes(adata, min_cells=3)
```

Genes detected in fewer than 3 cells are removed. These are too sparse for meaningful statistical analysis and add noise.

### Step 5.5: Highly Variable Gene (HVG) Selection

```python
sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=4000)
adata = adata[:, adata.var["highly_variable"]].copy()
```

**Why Seurat v3 method:** This method computes a variance-stabilizing transformation on the raw counts (before normalization), which is more robust than the default Scanpy method that operates on log-normalized data. It uses a regularized negative binomial model to identify genes with variance above the expected mean-variance relationship.

**Why 4,000 genes:** This is a balance between capturing biological signal and reducing noise. The standard recommendation is 2,000-5,000; we use 4,000 for a large dataset.

**Critical issue:** This step SUBSETS the AnnData to only HVG genes, discarding non-HVG genes from the saved file. This caused problems during consolidation (see Issues section).

### Step 5.6: Normalization

```python
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
```

**Library-size normalization:** Each cell's counts are scaled so the total UMI count equals 10,000, correcting for differences in sequencing depth between cells. The `log1p` transformation (log(1+x)) stabilizes variance and makes the data approximately normal, which is required for PCA and statistical tests.

### Step 5.7: Scaling

```python
sc.pp.scale(adata, max_value=10, zero_center=False)
```

**Why `zero_center=False`:** Standard scaling subtracts the mean, which converts a sparse matrix to a dense one (since the mean of a sparse column is non-zero). With 60,000+ cells and 4,000 genes, a dense float64 matrix would require ~1.8 GB vs ~50 MB sparse. Setting `zero_center=False` preserves sparsity at the cost of slightly less optimal PCA convergence.

**Why `max_value=10`:** Clips extreme values to prevent outlier genes from dominating PCA.

### Step 5.8: Dimensionality Reduction

```python
sc.tl.pca(adata, n_comps=50, svd_solver="arpack", zero_center=False)
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=50)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=1.0)
```

**PCA (50 components):** Reduces 4,000 genes to 50 principal components capturing the major axes of variation. `arpack` solver is efficient for sparse matrices.

**k-NN graph (k=10):** Constructs a shared nearest neighbor graph in PCA space. Each cell is connected to its 10 nearest neighbors. This graph is the foundation for both UMAP and Leiden clustering.

**UMAP:** Uniform Manifold Approximation and Projection for 2D visualization. Preserves local structure better than t-SNE and is faster.

**Leiden clustering (resolution=1.0):** Community detection on the k-NN graph. Resolution 1.0 is the default; higher values produce more clusters. Leiden is preferred over Louvain because it guarantees connected communities.

### Step 5.9: Output

Each sample produces:
- `{sample}_processed.h5ad` - Complete processed AnnData with all metadata
- QC figures: PCA variance ratio plot, UMAP colored by Leiden cluster

---

## 6. Sample Consolidation

### Script: `scripts/consolidate_samples.py`

### The Inner vs Outer Join Problem

When merging 30 samples that were independently processed, each has a different set of 4,000 HVG genes. The gene intersection (inner join) can be very small:

| Join Type | Genes Retained | Issue |
|-----------|---------------|-------|
| Inner | 209 | Only genes that are HVG in ALL 30 samples - far too few for meaningful analysis |
| Outer | 19,323 | Union of all genes that appear in any sample; missing values filled with 0 |

**We use outer join** because 209 genes is insufficient for DE analysis or clustering. The outer join retains 19,323 genes with some samples having zeros for genes that weren't in their HVG set.

**Root cause:** The `scripts/qc_preprocess.py` script subsets to HVG genes before saving. Ideally, all genes should be kept in the saved file (with HVG information in `var['highly_variable']`), and subsetting should only happen for PCA computation. This is a known design trade-off: per-sample HVG subsetting saves disk space but causes inner-join collapse.

### Consolidation Steps

```python
combined = ad.concat(adatas, join="outer", label="sample_id",
                     keys=[sample_ids], merge="same", index_unique="-")
# Re-run dimensionality reduction on combined data
sc.pp.scale(combined, max_value=10, zero_center=False)
sc.tl.pca(combined, n_comps=50, svd_solver="arpack", zero_center=False)
sc.pp.neighbors(combined, n_neighbors=10, n_pcs=50)
sc.tl.umap(combined)
sc.tl.leiden(combined, resolution=1.0)
```

**Result:** 254,519 cells x 19,323 genes, 83 Leiden clusters.

---

## 7. MORF Barcode Demultiplexing

### Script: `scripts/demux_morf_barcodes.py`

### The MORF Library System

The MORF (Mammalian ORF) library contains 3,550 TF ORF constructs, each with a unique 24-bp barcode sequence. When a cell is transduced with a lentiviral MORF construct:

1. The cell integrates one ORF construct into its genome
2. The cell expresses both the TF ORF and the barcode
3. The barcode can be read out by a separate sequencing library (not from standard gene expression)

### What We Have

The GEO deposit includes `GSM6681047_180124_TFmap.csv.gz`:
```
CGTCTACCATGCCCGA,MXD3-NM_031300
ATGAGGGCACGTCTCT,AMB
GCAATCACAGCCAATT,HES5-NM_001010926
CAGCTAATCACCAGGC,NA
```

- **76,234 rows** (one per cell in the pooled screen)
- **87 unique TF identities** (gene name + RefSeq isoform)
- **AMB** = ambiguous (barcode matched multiple ORFs)
- **NA** = no barcode detected (7,451 cells after QC)

### Missing Controls: GFP and mCherry

**Critical finding:** The original MORF library includes **2 controls** — GFP (`TFORF3549`) and mCherry (`TFORF3550`) — which are fluorescent proteins that are not transcription factors and should not drive differentiation. These serve as negative controls in the screen. Joung et al. used these controls in their analysis (visible in Figure 2A of the original paper).

However, **GFP and mCherry are absent from the deposited TFmap file** (`GSM6681047_180124_TFmap.csv.gz`). None of the 87 unique TF labels in the TFmap include GFP or mCherry. We verified their 24-bp barcodes from mmc2.xlsx Table S1A:
- **GFP (TFORF3549):** `GCTGACTCCTTCTTGGGAATCTGC`
- **mCherry (TFORF3550):** `AGAGAATATCACGTCCGTGCAAAG`

These barcodes simply do not appear in the pre-computed TFmap. Since the raw barcode sequencing reads were not deposited on GEO, we cannot remap them ourselves. The most likely explanation is that GFP/mCherry cells were filtered out before creating the deposited mapping.

**Are the NA cells a substitute for controls?** We investigated whether the 7,451 "undetected" (NA) cells could serve as untransfected controls. Comparing QC metrics:

| Status | Cells | Median genes | Median UMIs | Median mito% |
|--------|-------|-------------|-------------|-------------|
| Assigned | 60,997 | 2,957 | 11,738 | 3.6% |
| Ambiguous | 8,570 | 2,908 | 11,405 | 3.6% |
| Undetected (NA) | 7,451 | 2,768 | 10,443 | 3.5% |
| **EB controls** | **18,433** | **1,020** | **2,068** | **2.2%** |

NA cells look like transduced perturb cells (high gene/UMI counts), not like untransfected EB controls (much lower counts). They also don't cluster separately — they're distributed across all Leiden clusters at 10–20%. **Conclusion: NA cells are transduced cells with failed barcode detection, not usable controls.**

### Solution: EB Cells as Negative Control + Background Subtraction

Since GFP/mCherry controls are absent, we use **EB (embryoid body) cells** from the deposited EB_S1/EB_S2 samples as the negative control for per-TF DE. The EB cells are untransfected — they went through the same culture conditions but received no lentiviral MORF construct.

**Important caveat:** The EB samples (batch 200209 / February 2020) and the perturb samples (batch 180124 / January 2018) come from different experimental batches ~2 years apart. This introduces two systematic confounds:
1. **Batch effect:** Systematic gene expression differences between experiments
2. **Transduction effect:** All perturb cells share lentiviral integration and selection stress absent in EB cells

To disentangle TF-specific signal from these shared confounds, we apply a **background subtraction** step:

1. Run per-TF DE with EB as reference: `sc.tl.rank_genes_groups(..., reference="EB_control")`
2. Identify **background genes** = genes significantly DE (|log2FC| > 0.5, FDR < 0.05) in ≥70% of all 61 TF groups. The threshold is computed as `ceil(0.70 × 61) = 43` TFs, rounding up to ensure strict ≥70% inclusion. These represent batch/transduction effects shared across nearly all TFs.
3. For each TF, remove background genes to obtain **TF-specific DEGs** — genes uniquely or predominantly affected by that particular TF.

**Background subtraction results:**

| Metric | Value |
|--------|-------|
| Background genes (DE in ≥43 of 61 TFs vs EB) | 1,946 |
| TFs with specific DEGs | **59 / 61** |
| TFs with specific DEGs (one-vs-rest, before) | 27 / 61 |

This more than doubles the number of detectable TFs. Key comparisons:

| Reference hierarchy | Pros | Cons | Use case |
|---------------------|------|------|----------|
| **GFP/mCherry (ideal, unavailable)** | Same batch, same transduction | Not deposited | Would be the gold standard |
| **EB + background subtraction (implemented)** | Proper untransfected baseline, high sensitivity | Batch confound requires correction | Default pipeline mode |
| **One-vs-rest (fallback)** | Same batch, no correction needed | Low sensitivity, misses subtle TFs | When no external control is available |

**ASCL1 comparison across approaches:**

| Approach | Total DEGs | TF-Specific DEGs | Top Genes |
|----------|-----------|-------------------|-----------|
| vs-rest (one-vs-rest) | 242 | 242 | TFF3, CALCA, IGFBP5 |
| vs-EB raw | 1,283 | — (includes 1,946 background genes) | RPS4X, RPS12 ← batch artifacts |
| vs-EB after background subtraction | — | 43 | TFF3, FOXA2, CALCA ← correct ASCL1 targets |

The background-subtracted results are more specific: they recover the known ASCL1 neuronal targets (TFF3, FOXA2, CALCA) without the ribosomal/housekeeping gene contamination that dominates the raw vs-EB output.

**Command (recommended):**
```bash
MPLBACKEND=Agg .venv/bin/python scripts/consolidate_perturb_demuxed.py \
  --input-dir results/tf_atlas/processed/per_sample_demuxed \
  --eb-dir results/tf_atlas/processed/per_sample \
  --output results/tf_atlas/processed/perturb_combined_with_eb.h5ad \
  --deg-outdir results/tf_atlas/deg_per_tf \
  --figdir results/tf_atlas/figures/perturb \
  --join outer
```

**Output files:**
- `results/tf_atlas/deg_per_tf/deg_wilcoxon_{TF}_vs_EB_control.csv` — Raw per-TF DEGs vs EB
- `results/tf_atlas/deg_per_tf/specific/deg_wilcoxon_{TF}_vs_EB_specific.csv` — TF-specific DEGs (background removed)
- `results/tf_atlas/deg_per_tf/specific/deg_summary_per_tf_vs_EB_specific.csv` — Summary table
- `results/tf_atlas/deg_per_tf/background_genes_transduction_batch.csv` — 1,946 background genes

### Barcode Matching Process

```python
# Cell obs_names: "AAACCTGAGATGGGTC-1-GSM6681039_180124_perturb_S1"
# TFmap barcodes: "AAACCTGAGATGGGTC"
# Extract bare 10x barcode by splitting on first "-"
barcode_10x = obs_name.split("-")[0]
tf_label = tfmap.get(barcode_10x, "unmapped")
```

**Gene name extraction:**
```python
# "HOPX-NM_139212" -> "HOPX"
match = re.match(r"^(.+?)-NM_", tf_label)
gene_name = match.group(1)
```

### Demultiplexing Results

| Metric | Value |
|--------|-------|
| Total cells (8 perturb samples) | 77,018 |
| Assigned to specific TF | 60,997 (79.2%) |
| Ambiguous (AMB) | ~8,570 (11.1%) |
| Undetected (NA) | ~8,451 (11.0%) |
| Unmapped | 0 (0.0%) |

**Assignment rate per replicate:** 77.1% - 81.0% (highly consistent)

**Top TFs by cell count:**
| TF | Cells |
|----|-------|
| ID4 | 2,142 |
| HES5 | 2,140 |
| HES1 | 1,573 |
| MEIS1 | 1,424 |
| MXD3 | 1,315 |
| NFIC | 1,294 |
| OTX1 | 1,112 |
| FOS | 990 |

### TF Detection Funnel: From 3,550 ORFs to 61 Analyzed TFs

The MORF library contains 3,550 TF ORFs, but only a fraction are detectable in the pooled screen. Joung et al. also observed this — their published Table S1B (in mmc2.xlsx) ranks only 90 top TFs across multiple validation assays:

**Joung et al. (2023) supplementary tables:**

| Table | Contents | Entries |
|-------|----------|---------|
| Table S1A | Full MORF library (all ORFs with barcode sequences) | 3,550 |
| Table S1B | Top-ranked TFs across arrayed, reporter, Flow-FISH, and scRNA-seq assays | 90 |
| Table S1C | Astrocyte differentiation hits | 54 |
| Table S1D | Cardiomyocyte differentiation hits | 80 |

**Our detection funnel:**

| Stage | TFs | Why reduced |
|-------|-----|-------------|
| MORF library | 3,550 | Full library of TF ORFs screened |
| TFmap assignments | 87 | Only 87 TFs had cells with detectable barcodes in the 8 perturb samples |
| After min cell filter (≥20) | 61 | 26 TFs had fewer than 20 assigned cells — too few for reliable DE |
| With significant DE signatures | 27 | Only 27 of 61 TFs showed significant DEGs (|log2FC| > 0.5, FDR < 0.05) |

The large drop from 3,550 → 87 reflects that most ORF constructs either did not transduce efficiently, did not survive selection, or had effects too subtle to distinguish from other TFs. The 87 TFs we detect are roughly consistent with the 90 TFs Joung et al. ranked in Table S1B, confirming that our TFmap-based detection captures the same set of biologically active TFs.

---

## 8. Differential Expression Analysis

### Two-Level DE Strategy

We performed DE at two complementary levels, each requiring different subsets of the 30 samples:

**For per-TF DE (pooled screen analysis):**
- Only the **8 perturb samples** + the **TFmap file** for demultiplexing are needed
- This gives 61 TFs (with ≥20 cells), one-vs-rest DE, 27 TFs with significant signatures
- No external control needed — each TF is compared against all other TF-expressing cells

**For condition-level DE:**
- The **EB samples** are needed as the untransfected baseline control
- The **individual overexpression samples** (ASCL1, EOMES, NFIB, PAX6, RFX4) and others (DS, GW, TFv2d56) are compared against EB
- This gives much higher statistical power: e.g., ASCL1 yields 3,338 DEGs at condition level vs only 242 in the pooled screen

**Why we use both:** The two analyses are complementary:
- Pooled screen → **breadth** (61 TFs profiled simultaneously)
- Individual overexpressions → **depth** (10–14x more DEGs per TF)
- The condition-level results validate the pooled screen findings
- The EB control is essential as the untransfected baseline

If the goal were only the pooled screen per-TF analysis, the 8 perturb samples alone would suffice. But the paper's full story — including condition-level DE, pathway convergence across conditions, and the power comparison between pooled vs dedicated experiments — requires all 30 samples.

### 8.1 Condition-Level DE

**Script:** `scripts/deg_analysis.py`
**Design:** Each experimental condition vs embryoid body (EB) control
**Method:** Wilcoxon rank-sum test (primary) + t-test (secondary)
**Thresholds:** |log2FC| > 1, adjusted p < 0.05

| Condition | DEGs | Up | Down |
|-----------|------|----|------|
| perturb (pooled) | 5,641 | 3,882 | 1,759 |
| TFv2d56 | 3,806 | 2,012 | 1,794 |
| EOMES | 3,685 | 2,051 | 1,634 |
| NFIB | 3,500 | 1,700 | 1,800 |
| PAX6 | 3,390 | 1,678 | 1,712 |
| GW | 3,379 | 1,727 | 1,652 |
| ASCL1 | 3,338 | 1,549 | 1,789 |
| RFX4 | 3,320 | 2,433 | 887 |
| DS | 1,910 | 1,190 | 720 |

### 8.2 Per-TF DE (Pooled Screen)

**Script:** `consolidate_perturb_demuxed.py`
**Design:** Each TF vs EB control (with background subtraction), or one-vs-rest (fallback)
**Method:** Wilcoxon rank-sum test
**Thresholds:** |log2FC| > 0.5, adjusted p < 0.05
**Minimum cells per TF:** 20

**Why EB control + background subtraction (current default):** The EB samples (untransfected embryoid bodies) provide a clean negative-control baseline. However, because the EB and perturb samples come from different batches, comparing any TF to EB reveals both TF-specific effects and batch/transduction artifacts. To isolate TF-specific signal, we identify 1,946 "background" genes that appear as significant DEGs in ≥70% of TF groups — these represent common batch and transduction effects. After removing background genes, 59/61 TFs have specific DEG signatures, compared to only 27/61 with the legacy one-vs-rest approach.

**Why one-vs-rest was previously used:** The original MORF library includes GFP and mCherry as negative controls, and Joung et al. used them in their analysis (Figure 2A). However, these controls are **absent from the deposited TFmap file** (see Section 7: Missing Controls), so we cannot identify control cells in our data. Without the EB alternative, the one-vs-rest approach — comparing each TF's cells against all other TF-expressing cells — is the standard fallback for pooled screens. The `--eb-dir` flag is optional; omitting it preserves the old one-vs-rest behavior.

**Why relaxed threshold (0.5 vs 1.0):** Per-TF cell counts (median 641) are much smaller than condition-level samples (thousands of cells), reducing statistical power. The |logFC| > 0.5 threshold captures more subtle but biologically real effects.

**Result (vs EB with background subtraction):** 61 TFs analyzed, 59 with specific signatures

| TF | Cells | Specific DEGs | Up | Down | Top Up Genes |
|----|-------|---------------|-----|------|-------------|
| HOPX | 6,645 | 2,861 | 1,882 | 979 | HOPX, PAX6, SOX1, VIM |
| MAZ | 4,672 | 2,585 | 1,691 | 894 | MAZ, TPT1, ENO1. |
| PAX6 | 3,913 | 2,412 | 1,569 | 843 | PAX6, SOX1, FGF8 |
| ASCL1 | 155 | 43 | 29 | 14 | TFF3, FOXA2, CALCA, SPTSSB |
| FEZF2 | 703 | 1,033 | 680 | 353 | FOXA2, TFF3, FOXB1, SOX21 |
| FOS | 990 | 1,128 | 702 | 426 | ANXA1, CDH13, UTF1, EGR1 |

**Result (one-vs-rest, legacy):** 61 TFs analyzed, 27 with significant signatures

| TF | Cells | DEGs | Up | Down | Top Up Genes |
|----|-------|------|----|------|-------------|
| ASCL1 | 155 | 242 | 51 | 191 | TFF3, CALCA, IGFBP5, SIX3 |
| FEZF2 | 703 | 173 | 93 | 80 | FOXA2, TFF3, FOXB1, SOX21 |
| SOX9 | 378 | 145 | 72 | 73 | SIX6, MPZ, TM4SF18 |
| FOS | 990 | 136 | 97 | 39 | ANXA1, CDH13, UTF1 |
| NFIC | 1,294 | 117 | 36 | 81 | NUPR1, S100A14, ACTG2 |
| OTX1 | 1,112 | 94 | 56 | 38 | GFRA1, FEZF1, TMEM88 |
| EGR1 | 684 | 67 | 55 | 12 | HBA2, CBR3, TMEM158 |
| HES1 | 1,573 | 63 | 27 | 36 | SHISA3, LIMCH1, APELA |
| NFIB | 755 | 55 | 29 | 26 | S100A14, CHST2, CAV1 |
| TCF7L2 | 328 | 49 | 17 | 32 | TCF7L2, CXCL3, FZD2 |

### Why Wilcoxon Over t-test

The Wilcoxon rank-sum test (Mann-Whitney U) is non-parametric and does not assume normal distribution. scRNA-seq data is zero-inflated and overdispersed, violating normality assumptions. The Wilcoxon test is more robust for this data type and is the recommended default in Scanpy.

---

## 9. Functional Enrichment Analysis

### Script: `scripts/enrichment_analysis.py`

### 9.1 Over-Representation Analysis (ORA) via Enrichr

**Method:** Fisher's exact test (hypergeometric test)
**Gene set libraries:** GO Biological Process 2023, KEGG 2021 Human
**Input:** List of significant DEGs (|logFC| > 1, FDR < 0.05 for condition-level; |logFC| > 0.5 for per-TF)
**Minimum DEGs required:** 5

ORA tests whether a gene list is enriched for genes in a known pathway, comparing the overlap to what would be expected by chance.

### 9.2 Preranked GSEA

**Method:** Preranked Gene Set Enrichment Analysis
**Ranking metric:** log2 fold change (descending)
**Parameters:** 1,000 permutations, min_size=15, max_size=500, seed=42
**Minimum genes:** 15

GSEA does not require a significance threshold cutoff - it uses the full ranked gene list. This captures subtle coordinated changes that individual gene tests might miss.

**Important implementation note:** In the EB-control per-TF branch, we write
`results/tf_atlas/deg_per_tf/specific/deg_wilcoxon_{TF}_vs_EB_specific.csv` as pre-filtered
TF-specific DEG lists (not full ranked tables). Therefore, the pipeline runs ORA
on these per-TF files and skips preranked GSEA (`--skip-gsea`) to avoid
invalid rank-based enrichment on truncated inputs. Condition-level enrichment
still runs both ORA and GSEA on full ranked DEG tables.

### Condition-Level Enrichment Results

- **46,637 ORA terms** across 9 conditions
- **22,689 GSEA terms** across 9 conditions
- **3,801 significant ORA terms** (adjusted p < 0.05)

Top convergent pathways:
- **Wnt signaling** (ASCL1, EOMES, RFX4, TFv2d56)
- **Neurogenesis/axon guidance** (ASCL1, PAX6, NFIB, FEZF2)
- **EMT** (EOMES, DS)
- **Hippo/YAP signaling** (FOS, SOX9, TFv2d56)

### Per-TF Enrichment Results

- **6,118 ORA terms** across 61 TFs
- **GSEA skipped** for EB-specific per-TF DEG lists (pre-filtered inputs)
- **207 significant ORA terms** (adjusted p < 0.05) across 13 TFs

Key TF-specific signatures:
| TF | Significant ORA Terms | Top Pathways |
|----|----------------------|--------------|
| FEZF2 | 39 | Negative regulation of cell/neuron differentiation |
| EGR1 | 30 | Cardiac muscle development, Hippo signaling |
| FOS | 22 | Focal adhesion, proteoglycans in cancer |
| SOX9 | 17 | Cellular response to zinc/copper ions |
| NFIC | 13 | Collagen biosynthetic process regulation |
| ASCL1 | 10 | MicroRNAs in cancer, cell cycle G1/S |
| HES1 | 6 | FoxO signaling, heart tube development |
| NFIB | 6 | Blood coagulation, wound healing |
| OTX1 | 3 | Brain development, CNS development |

### Heatmap Visualization

**Script:** `scripts/generate_heatmap.py`

A clustered heatmap (seaborn clustermap) of the top 20 most recurrent enriched terms across 11 TFs reveals distinct functional modules:
- **Metal ion response cluster:** SOX9, NFIB, FEZF2
- **Cardiac/muscle cluster:** EGR1, HES1, OTX1
- **Adhesion/EMT module:** FOS, NFIC

---

## 10. Batch Effects Assessment

We checked for technical batch effects across the 8 pooled screen replicates (perturb_S1 through S8) using Harmony integration. Harmony converged in just **3 iterations** (out of max 20), and the before/after UMAP visualizations showed only minor differences. The per-replicate demux assignment rates were highly consistent (77–81%).

**Conclusion:** Batch effects are minimal and do not confound the analysis. We do not apply batch correction to the data used for DE or enrichment, because:
1. Harmony corrects the PCA embedding, not the raw counts — so it would not change DE results
2. The batch effects are small enough that correction is unnecessary
3. Applying correction across the full 30 samples (which are intentionally different conditions) would remove real biological signal

The batch correction script (`scripts/batch_correction_and_ranking.py`) is retained in the pipeline for verification purposes but its output is not used in downstream analyses.

---

## 11. Validation Against Published Rankings

### Method

Joung et al. published TF rankings in mmc2.xlsx Table S1B (90 top-ranked TFs) based on multiple assays:
- Arrayed validation
- Reporter assay
- Flow-FISH (2 and 10 gene panels)
- scRNA-seq rank
- Average rank across all assays

We compare our per-TF DEG count (a measure of transcriptional remodeling strength) against these published ranks.

**Note on correlation sign:** Joung et al.'s rankings are ordinal where **rank 1 = strongest TF**. TFs with more DEGs in our analysis should have lower (better) ranks, producing a negative Spearman rho. This negative rho represents **positive agreement** — our strongest TFs are also their strongest TFs.

### Results

| Comparison | Spearman rho | p-value | n TFs | Agreement |
|-----------|-------------|---------|-------|-----------|
| DEG count vs scRNA-seq Rank | **-0.316** | **0.013** | 61 | **Significant positive agreement** |
| DEG count vs Average Rank | -0.219 | 0.143 | 46 | Consistent trend |

The significant correlation with scRNA-seq rank (p = 0.013) validates that our independently derived per-TF signatures positively agree with the original study's findings — TFs we identify as strong transcriptional remodelers were also highly ranked by Joung et al. The weaker correlation with Average Rank is expected because that metric combines non-scRNA-seq assays (arrayed, reporter, Flow-FISH) that measure different aspects of TF function.

---

## 12. Paper Generation

### LaTeX Compilation

The paper is written in LaTeX (`paper/tf_atlas_analysis.tex`) with:
- 13 pages
- 8 figures (UMAPs, bar plots, dotplots, heatmap, scatter plots)
- 4 supplementary CSV tables
- 13 references (BibTeX)
- `unsrtnat` bibliography style

### Compilation Commands

```bash
cd paper
pdflatex -interaction=nonstopmode tf_atlas_analysis.tex
bibtex tf_atlas_analysis
pdflatex -interaction=nonstopmode tf_atlas_analysis.tex
pdflatex -interaction=nonstopmode tf_atlas_analysis.tex  # Third pass resolves all references
```

### arXiv Submission Bundle

Use the helper script to rebuild the manuscript and package a clean source bundle:

```bash
bash scripts/package_arxiv_submission.sh
```

This creates:
- `paper/arxiv_submission/` — source tree containing the `.tex`, `.bbl`, figures, and supplementary CSV files
- `paper/tf_atlas_analysis_arxiv.tar.gz` — ready-to-upload tarball for arXiv

### Paper Structure

1. **Abstract** - Key findings and statistics
2. **Introduction** - TF biology, MORF library, motivation
3. **Methods** - QC, demux, DE, enrichment, software
4. **Results**
   - 3.1 Dataset overview and QC (Figure 1)
   - 3.2 MORF barcode demultiplexing (Figure 2)
   - 3.3 Per-TF differential expression (Figure 3, Table 1)
   - 3.4 Condition-level DE
   - 3.5 Pathway enrichment - condition level (Figure 4)
   - 3.6 Per-TF pathway enrichment (Figure 5)
   - 3.7 TF-pathway heatmap (Figure 6)
   - 3.8 Batch correction (Figure 7)
   - 3.9 Validation against published rankings (Figure 8)
5. **Discussion** - Interpretation, power considerations, limitations
6. **Conclusion**
7. **Supplementary Materials** - Tables S1-S4
8. **References** (13 citations)

---

## 13. Issues Encountered and Fixes

### Issue 1: Inner Join Gene Collapse (209 genes)

**Problem:** When consolidating 30 per-sample h5ad files with inner join, only 209 genes were shared across all samples.
**Cause:** Each sample independently selects 4,000 HVG genes, but different samples select different genes. The intersection across 30 samples is tiny.
**Fix:** Switch to outer join (`--join outer`), retaining the union of 19,323 genes.
**Lesson:** Per-sample HVG subsetting before saving is a common pitfall. Ideally, save all genes and only subset for PCA.

### Issue 2: DEG Script KeyError on Control Group

**Problem:** `sc.get.rank_genes_groups_df(adata, group="0")` failed with KeyError because group "0" was the EB control reference and not stored in the results.
**Fix:** Filter out the control group before iterating:
```python
groups = [g for g in adata.obs[group_key].unique() if g != control_label]
```

### Issue 3: Runner Script Hardcoded Dropbox Path

**Problem:** The `run_tf_atlas_full_per_sample_nohup.sh` had a hardcoded Dropbox path (`<local Dropbox path>`) that was wrong (WSL path mismatch and a misspelling of the directory name).
**Fix:** Made Dropbox sync optional via `DROPBOX_UCSD_ROOT` environment variable.

### Issue 4: Runner Script Deleted Local Results

**Problem:** After syncing to Dropbox, the script deleted local processed files, making re-analysis impossible without Dropbox access.
**Fix:** Changed to only delete raw intermediates; keep processed + figures locally.

### Issue 5: Download Script No Progress

**Problem:** `urllib.request.urlretrieve` showed no progress for the 18 GB download.
**Fix:** Rewrote to prefer wget (with resume via `-c`) or curl, with urllib fallback showing manual progress bar.

### Issue 6: Deprecated `save=` Argument in Scanpy Plotting

**Problem:** `sc.pl.rank_genes_groups(..., save=...)` raised FutureWarning (deprecated).
**Fix:** Use `show=False` then `plt.savefig()`.

### Issue 7: `cp -a` Not Supported in WSL

**Problem:** `cp -a` caused interactive prompts on some systems.
**Fix:** Use `cp -R` in all scripts. Prefer `rsync -a` when available.

### Issue 8: `.gitignore` Figures Rule Too Broad

**Problem:** Pattern `figures/` matched `results/tf_atlas/figures/`, preventing those from being tracked.
**Fix:** Change to `/figures/` (anchored to repo root).

### Issue 9: No GFP Control in Perturb Samples

**Problem:** Expected GFP control cells in the pooled screen for per-TF DE, but none were present in the TFmap. GFP (`TFORF3549`, barcode `GCTGACTCCTTCTTGGGAATCTGC`) and mCherry (`TFORF3550`, barcode `AGAGAATATCACGTCCGTGCAAAG`) barcodes confirmed in mmc2.xlsx Table S1A, but absent from the deposited TFmap mapping.
**Fix (v1):** Use one-vs-rest DE design (standard for pooled screens without dedicated controls) — detected 27/61 TFs.
**Fix (v2, current):** Use EB cells as negative control + background subtraction to remove batch/transduction artifacts. Added `--eb-dir` flag to `consolidate_perturb_demuxed.py`. This improved detection from 27/61 to 59/61 TFs with specific DEG signatures.

### Issue 10: Harmony Output Shape Mismatch

**Problem:** `ho.Z_corr` was (n_pcs, n_cells) instead of expected (n_cells, n_pcs), causing AnnData validation error.
**Fix:** Check shape and transpose if needed:
```python
z = ho.Z_corr
if z.shape[0] == pca_matrix.shape[1]:  # (n_pcs, n_cells)
    z = z.T
```

### Issue 11: MORF Barcodes Not in Gene Expression Data

**Problem:** Initially assumed MORF barcodes would appear as features in the 10x count matrix. They don't - the perturb samples only have standard Ensembl genes (33,694 genes, all with ENSG IDs).
**Discovery:** Found the separate `TFmap.csv.gz` file in the extracted data, which contains pre-computed cell-to-TF assignments from the barcode library sequencing.

---

## 14. Key Findings

### 14.1 EB-Based Re-analysis Recovers the Strongest TF Remodelers

Under the current EB-control plus background-subtraction analysis, the strongest pooled-screen transcriptional remodelers are HOPX (2,861 TF-specific DEGs), MAZ (2,585), PAX6 (2,412), FOS (1,128), and FEZF2 (1,033). This ranking differs sharply from the legacy one-vs-rest view because shared batch/transduction programs are removed before interpreting TF-specific effects. The result is a cleaner biological ranking in which high-signal regulators such as HOPX, MAZ, and PAX6 emerge from the pooled screen with signatures consistent with their established developmental roles.

### 14.2 TF-Specific Pathway Modules

Clustering of enrichment results reveals three distinct TF functional modules:
- **Metal ion response:** SOX9, NFIB, FEZF2 (zinc/copper ion signaling)
- **Cardiac development:** EGR1, HES1, OTX1 (cardiac muscle, heart tube, Hippo)
- **Adhesion/ECM:** FOS, NFIC (focal adhesion, collagen biosynthesis)

### 14.3 EB-Control Background Subtraction Recovers 32 Additional TFs

Using EB cells as a negative control and applying background subtraction to remove 1,946 batch/transduction-related genes, we improved per-TF DE detection from 27/61 TFs (one-vs-rest) to 59/61 TFs with specific signatures. This demonstrates that many TFs with subtle effects (undetectable in one-vs-rest) have genuine transcriptional programs detectable against a proper baseline once confounds are removed.

### 14.4 Pooled vs Dedicated Overexpression Power Difference

ASCL1 shows 3,338 DEGs at the condition level (dedicated overexpression) vs 242 DEGs in the pooled screen (one-vs-rest). This ~14x difference quantifies the statistical power trade-off of pooled designs. Pooled screens sacrifice per-TF sensitivity for massively parallel profiling.

### 14.5 Convergent Pathway Activation

Multiple TFs converge on Wnt signaling, neurogenesis, and Hippo pathways at the condition level, suggesting these are common downstream effector programs in the embryoid body differentiation context rather than TF-specific responses.

### 14.6 Validation of Published Rankings

Our per-TF signatures significantly correlate with Joung et al.'s scRNA-seq rankings (Spearman rho = -0.316, p = 0.013). Because Joung et al.'s rankings are ordinal with rank 1 = strongest TF, the negative rho represents **positive agreement** — TFs with more DEGs in our analysis receive lower (better) ranks in the original study. This confirms that our independent re-analysis captures the same biological signal despite different analytical methods.

---

## 15. File Reference

### Scripts

| Script | Purpose | Input | Output |
|--------|---------|-------|--------|
| `scripts/setup_and_run.sh` | Full pipeline bootstrap | None (downloads everything) | All results |
| `scripts/download_gse216481.py` | Download GEO data | GEO accession | `data/tf_atlas/raw/` |
| `scripts/build_tf_atlas_h5ad_from_mtx.py` | MTX -> h5ad | Extracted MTX triples | Per-sample h5ad |
| `scripts/qc_preprocess.py` | QC + preprocessing | Raw h5ad | Processed h5ad + figures |
| `scripts/run_tf_atlas_full_per_sample_nohup.sh` | Batch per-sample processing | Input dir | 30 processed h5ad files |
| `scripts/consolidate_samples.py` | Merge samples | Per-sample h5ad dir | Combined h5ad |
| `scripts/demux_morf_barcodes.py` | MORF barcode mapping | TFmap + perturb h5ad | Demuxed h5ad |
| `scripts/consolidate_perturb_demuxed.py` | Per-TF consolidation + DE | Demuxed h5ad dir + EB h5ad dir | Combined h5ad + DEG CSVs |
| `scripts/deg_analysis.py` | Condition-level DE | Combined h5ad | DEG CSVs |
| `scripts/enrichment_analysis.py` | ORA + GSEA | DEG CSVs | Enrichment CSVs + plots |
| `scripts/batch_correction_and_ranking.py` | Harmony + validation | Perturb h5ad + `source_materials/mmc2.xlsx` | Corrected h5ad + figures |
| `scripts/generate_heatmap.py` | TF-pathway heatmap | Enrichment CSVs | Heatmap PNG |

### Key Data Files (gitignored, regenerable)

| Path | Size | Description |
|------|------|-------------|
| `data/tf_atlas/raw/GSE216481_RAW.tar` | 18 GB | Raw GEO download |
| `data/tf_atlas/raw/extracted/` | 16 GB | Extracted MTX triples + TFmap |
| `results/tf_atlas/processed/per_sample/` | 2.5 GB | 30 per-sample processed h5ad |
| `results/tf_atlas/processed/per_sample_demuxed/` | 0.5 GB | 8 demuxed perturb h5ad |
| `results/tf_atlas/processed/tf_atlas_combined.h5ad` | 0.5 GB | All 30 samples combined |
| `results/tf_atlas/processed/perturb_combined.h5ad` | 0.3 GB | Perturb samples combined (assigned cells only, one-vs-rest) |
| `results/tf_atlas/processed/perturb_combined_with_eb.h5ad` | 0.4 GB | Perturb assigned + EB control cells combined |
| `results/tf_atlas/processed/perturb_combined_harmony.h5ad` | 0.3 GB | Harmony-corrected |

### Paper Files (in git)

| Path | Description |
|------|-------------|
| `paper/tf_atlas_analysis.tex` | LaTeX source |
| `paper/tf_atlas_analysis.pdf` | Compiled PDF (13 pages) |
| `paper/references.bib` | 13 BibTeX references |
| `paper/figures/` | 8 figures (PNG) |
| `paper/supplementary/` | 4 CSV tables |
| `scripts/package_arxiv_submission.sh` | Build + package arXiv submission bundle |
| `paper/tf_atlas_analysis_arxiv.tar.gz` | Generated arXiv upload archive |

---

## 16. Reproducing the Analysis

### From Scratch (New Machine)

```bash
# 1. Clone the repository
git clone https://github.com/arkajain27/tf-atlas-signatures.git
cd tf-atlas-signatures

# 2. Run the full pipeline (handles everything)
bash scripts/setup_and_run.sh

# 3. Run batch correction and ranking validation
MPLBACKEND=Agg .venv/bin/python scripts/batch_correction_and_ranking.py

# 4. Generate heatmap
MPLBACKEND=Agg .venv/bin/python scripts/generate_heatmap.py

# 5. Compile the paper
cd paper
pdflatex -interaction=nonstopmode tf_atlas_analysis.tex
bibtex tf_atlas_analysis
pdflatex -interaction=nonstopmode tf_atlas_analysis.tex
pdflatex -interaction=nonstopmode tf_atlas_analysis.tex

# 6. Build the arXiv submission bundle
cd ..
bash scripts/package_arxiv_submission.sh
```

### Partial Re-runs

Every step is idempotent. To re-run only specific steps:

```bash
# Re-run just the per-TF DE (with EB control, recommended)
MPLBACKEND=Agg .venv/bin/python scripts/consolidate_perturb_demuxed.py \
  --input-dir results/tf_atlas/processed/per_sample_demuxed \
  --eb-dir results/tf_atlas/processed/per_sample \
  --output results/tf_atlas/processed/perturb_combined_with_eb.h5ad \
  --deg-outdir results/tf_atlas/deg_per_tf --join outer

# Re-run just the per-TF DE (one-vs-rest fallback, no EB)
MPLBACKEND=Agg .venv/bin/python scripts/consolidate_perturb_demuxed.py \
  --input-dir results/tf_atlas/processed/per_sample_demuxed \
  --output results/tf_atlas/processed/perturb_combined.h5ad \
  --deg-outdir results/tf_atlas/deg_per_tf --join outer
```

### System Requirements

- **Disk:** ~40 GB free (18 GB download + 16 GB extraction + ~6 GB results)
- **RAM:** 16 GB recommended (the combined h5ad with 254K cells x 19K genes requires ~8 GB)
- **Python:** 3.10+
- **OS:** Linux (tested on WSL2 Ubuntu), macOS should also work
- **Network:** Required for GEO download and Enrichr API calls

---

*This manual documents the complete TF Atlas re-analysis pipeline as of March 2026. For the latest code and results, see the [GitHub repository](https://github.com/arkajain27/tf-atlas-signatures).*
