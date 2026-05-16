# Transcription Factor Atlas (Cell 2023) – Analysis Pipeline

## Key Identifiers

- **Paper:** Joung et al., Cell 186, 209–229 (Jan 5, 2023) – "A transcription factor atlas of directed differentiation."
- **GEO (raw + processed):** `GSE216481` (TF Atlas scRNA-seq and related data)
- **Reference atlas:** human fetal expression atlas `GSE156793` (Cao et al.)
- **Code:** Zenodo DOI `10.5281/zenodo.7466207` ([GitHub](https://github.com/fengzhanglab/Joung_TFAtlas_manuscript))
- **Western blots:** Mendeley `10.17632/8zhjwb2z54`

## Supplementary Files

Source materials from the original study are stored under `source_materials/` at the repository root.

- `source_materials/mmc2.xlsx` (Tables S1A–D): MORF library composition (3,550 ORFs), rankings, barcodes, astrocyte/cardiac hits
- `source_materials/mmc3.xlsx` (Tables S2A–C): Diffusion/velocity stats for TFs; pseudotime domain info
- `source_materials/mmc4.xlsx` (Table S3): NMF/correlation clustering labels for 3,266 TF ORFs
- `source_materials/mmc5.xlsx` (Tables S4A–B): Cluster marker genes and literature-mapped markers
- `source_materials/mmc6.xlsx` (Tables S5A–C): iNP/iCM time-course expression, DYRK1A perturbation DE, ChIP peak overlaps
- `source_materials/mmc7.xlsx` (Tables S6A–D): TF clusters vs tissue/cell-type signatures (broad + fine annotations)
- `source_materials/mmc8.xlsx` (Table S7): Reagents/resources (mirrors key resources table)

---

## Quick Start

From a fresh clone, run the entire pipeline with one command:

```bash
cd <repo-root>
bash scripts/setup_and_run.sh
```

This sets up the venv, downloads data (~18GB), and runs all steps below.

---

## Pipeline Overview

The pipeline has four main steps. Each takes the output of the previous step as input.

```
Step 1: Per-Sample QC + Preprocessing (30 samples independently)
  |
  v
Step 2: Consolidation (merge into one combined AnnData)
  |
  v
Step 3: Differential Expression (each TF vs GFP control)
  |
  v
Step 4: Functional Enrichment (GO/KEGG on DEG lists)
```

### Dataset Structure

The GEO dataset `GSE216481` contains 30 samples, each a 10x scRNA-seq experiment:

| Sample Type | Examples | Description |
|---|---|---|
| TF library screens | `TFv2d56_4w_S1/S2`, `TFv2d56_8w_S1/S2` | MORF library at 4 and 8 weeks |
| Perturbation screens | `perturb_S1` through `perturb_S8` | Main TF perturbation experiments |
| Individual TF overexpression | `ASCL1_S1/S2`, `EOMES_S1/S2`, `PAX6_S1/S2`, `NFIB_S1/S2`, `RFX4_S1/S2` | Single-TF experiments |
| Differentiation conditions | `DS_S1/S2`, `EB_S1/S2`, `GW_S1/S2` | Different media/protocols |

Each sample is stored as a 10x MTX triple: `*_matrix.mtx.gz`, `*_barcodes.tsv.gz`, `*_features.tsv.gz`.

---

## Step 1: Per-Sample QC + Preprocessing

**Script:** `scripts/qc_preprocess.py`
**Runner:** `scripts/run_tf_atlas_full_per_sample_nohup.sh`

### Why Per-Sample?

Each of the 30 samples has tens of thousands of cells. Processing them all at once would require loading a massive combined matrix into memory. Instead, we QC and preprocess each sample independently, then merge in Step 2. This keeps memory usage manageable and lets us inspect each sample's quality individually.

### 1a: Build AnnData from MTX

**Script:** `scripts/build_tf_atlas_h5ad_from_mtx.py`

Each 10x sample comes as three gzipped files:
- `*_matrix.mtx.gz` — sparse gene-by-cell count matrix (Market Matrix format)
- `*_barcodes.tsv.gz` — cell barcode list
- `*_features.tsv.gz` — gene ID and name list

The script reads these, transposes the matrix to cells-by-genes (AnnData convention), attaches barcode and gene metadata, and writes a per-sample `.h5ad` file.

### 1b: Quality Control Filtering

**Script:** `scripts/qc_preprocess.py`

scRNA-seq data contains low-quality cells (damaged, empty droplets, doublets) and uninformative genes. QC removes these before they distort downstream analysis.

**Metrics calculated:**
- `n_genes_by_counts` — number of genes detected per cell (genes with at least 1 read)
- `total_counts` — total UMI counts per cell
- `pct_counts_mt` — percentage of counts from mitochondrial genes (MT- prefix). High mitochondrial % indicates a dying/damaged cell whose cytoplasmic mRNA has leaked out while mitochondrial mRNA is retained.

**Filters applied:**

| Filter | Threshold | Rationale |
|---|---|---|
| Min genes per cell | >= 200 | Removes empty droplets and debris |
| Max mitochondrial % | < 10% | Removes dying/damaged cells |
| Min cells per gene | >= 3 | Removes genes detected in too few cells to be informative |

Cells failing any filter are removed entirely. Genes failing the min-cells filter are also dropped. This typically removes 5-15% of cells depending on experiment quality.

### 1c: Normalization

After filtering, raw UMI counts are not directly comparable across cells because different cells are sequenced to different depths (one cell might have 5,000 total UMIs, another 20,000). Normalization corrects for this.

**Steps:**
1. **`normalize_total(target_sum=10000)`** — Scale each cell's total counts to 10,000. If a cell had 5,000 UMIs, each gene's count is multiplied by 2. If it had 20,000, each is multiplied by 0.5. Now all cells have the same "library size."

2. **`log1p`** — Apply log(x + 1) transformation. This compresses the dynamic range (a gene going from 0 to 100 counts is biologically different from 100 to 200, but raw counts treat them the same). The +1 avoids log(0).

### 1d: Highly Variable Gene (HVG) Selection

Most genes are either not expressed or show minimal variation across cells. Only the most variable genes carry biological signal (e.g., marker genes that distinguish cell types).

**`highly_variable_genes(n_top_genes=4000, flavor='seurat_v3')`**

The Seurat v3 method:
1. Bins genes by mean expression level
2. Within each bin, fits a curve of variance vs. mean
3. Ranks genes by how much their variance exceeds the expected variance
4. Takes the top 4,000

This selects genes that vary more than expected by chance — cell-type markers, TF targets, etc. — while excluding housekeeping genes and technical noise.

After selection, only these 4,000 genes are kept for dimensionality reduction. The full gene set is preserved in the h5ad for later analysis if needed.

### 1e: Dimensionality Reduction

**PCA (Principal Component Analysis):**
- `sc.pp.scale(max_value=10, zero_center=False)` — Scale each gene to unit variance, cap extreme values at 10 standard deviations. `zero_center=False` keeps the matrix sparse (important for memory).
- `sc.tl.pca(n_comps=50)` — Reduce from 4,000 genes to 50 principal components. Each PC captures a pattern of correlated gene expression (e.g., PC1 might separate neurons from glia). 50 PCs capture the major biological variation while discarding noise.

**Neighbor Graph + UMAP + Leiden:**
- `sc.pp.neighbors(n_neighbors=10, n_pcs=50)` — For each cell, find its 10 nearest neighbors in the 50-dim PCA space. This builds a graph where edges connect similar cells.
- `sc.tl.umap()` — Embed the neighbor graph into 2D for visualization. UMAP preserves local structure (nearby cells in PCA space stay nearby in 2D) while also showing global clusters. **Note:** UMAP is for visualization only, not for quantitative analysis.
- `sc.tl.leiden(resolution=1.0)` — Community detection on the neighbor graph. Finds groups of densely connected cells (clusters). Resolution=1.0 is a default; higher values give more clusters.

### 1f: Per-Sample Output

For each of the 30 samples, Step 1 produces:
- `results/tf_atlas/processed/per_sample/<SAMPLE>_processed.h5ad` — filtered, normalized, with PCA/UMAP/Leiden
- `results/tf_atlas/figures/per_sample/<SAMPLE>/` — PCA variance plot + UMAP colored by Leiden cluster

---

## Step 2: Consolidation

**Script:** `scripts/consolidate_samples.py`

### What It Does

Merges all 30 per-sample AnnData objects into a single combined object, then re-runs dimensionality reduction on the combined data.

### Why Re-run PCA/UMAP?

The per-sample PCA embeddings from Step 1 are **not comparable** across samples. Each sample's PCA was computed on its own data, so PC1 in sample A means something completely different from PC1 in sample B. To compare cells across samples, we need a joint embedding.

### Process

1. **Load** all 30 `*_processed.h5ad` files, tag each cell with its `sample_id`

2. **Concatenate** with `ad.concat(join="inner")`:
   - `inner` join = keep only genes present in **all** 30 samples. Conservative but avoids missing values.
   - `outer` join = keep all genes, fill missing with zeros. More genes but introduces artificial zeros.
   - We use `inner` by default.

3. **Re-run the full dimensionality reduction stack** on the combined matrix:
   - Scale → PCA(50) → neighbors(k=10) → UMAP → Leiden
   - Now all cells from all 30 samples live in the **same** PCA/UMAP space
   - Clusters are defined across the full dataset

4. **Generate combined UMAP plots** colored by:
   - `sample_id` — to check for batch effects (if samples separate by batch rather than biology, we need batch correction)
   - `leiden` — to see the cluster structure

### Batch Effects (Caveat)

If the UMAP shows cells grouping by sample/batch rather than by biology, the pipeline has a `map_to_reference.py` script that can apply batch correction via `sc.tl.ingest`, Harmony, or BBKNN. This step is not in the default pipeline but can be added between Steps 2 and 3.

### Output

- `results/tf_atlas/processed/tf_atlas_combined.h5ad` — single object with all cells
- `results/tf_atlas/figures/combined/` — UMAP plots

---

## Step 3: Differential Expression (DE)

**Script:** `scripts/deg_analysis.py`

### Goal

For each perturbation, find which genes are significantly up- or down-regulated compared to the chosen control group. This identifies the transcriptional program activated by each perturbation.

### Two Statistical Tests

Both tests compare gene expression in perturbation cells vs. control cells, gene by gene:

**Wilcoxon rank-sum test (primary):**
- Non-parametric — makes no assumptions about the shape of expression distributions
- Compares whether expression values in the perturbation group tend to be higher or lower than in the control group
- Robust to outliers and the zero-inflated nature of scRNA-seq data
- More conservative (fewer false positives)

**t-test (secondary):**
- Parametric — assumes roughly normal distributions
- Compares means of the two groups
- More statistical power when assumptions hold
- Can give more false positives on skewed scRNA-seq data

Running both lets you assess robustness: genes significant in both tests are high-confidence hits.

### What Gets Computed

For each gene in each perturbation-vs-control comparison:
- **`logfoldchanges`** — log2(mean_perturbation / mean_control). Positive = upregulated in the perturbation group, negative = downregulated.
- **`pvals`** — raw p-value from the statistical test
- **`pvals_adj`** — Benjamini-Hochberg corrected p-value. When testing thousands of genes simultaneously, some will appear significant by chance. BH correction controls the false discovery rate (FDR): at adj_p < 0.05, we expect fewer than 5% of the "significant" genes to be false positives.

### Significance Thresholds

These are standard in the scRNA-seq field:
- **|log2FC| > 1** — at least 2-fold change in expression (up or down)
- **Adjusted p-value < 0.05** — statistically significant after multiple testing correction

### Interpreting Results

Example: if `deg_wilcoxon_ASCL1_vs_EB.csv` shows NEUROD1 with logFC=3.2 and adj_p=1e-45, this means ASCL1 overexpression causes an ~8-fold increase (2^3.2) in NEUROD1 expression relative to EB control, and this is extremely unlikely to be a false positive.

### Output

Per TF, per method:
```
results/tf_atlas/deg/
  deg_wilcoxon_ASCL1_vs_<CONTROL>.csv
  deg_ttest_ASCL1_vs_<CONTROL>.csv
  deg_wilcoxon_EOMES_vs_<CONTROL>.csv
  ...
  rank_genes_top20_<FIRST_TF>.png   # top 20 DEGs plot
```

### Note on Group Key

The DE script needs a metadata column that maps each cell to its TF identity. The raw data uses `sample_id` (e.g., `GSM6681076_180726_ASCL1_S1`), which encodes the TF name in the prefix. For the perturbation screen samples (`perturb_S1-S8`), individual cell-to-TF assignment requires the MORF barcode metadata from `source_materials/mmc2.xlsx` Table S1A. This metadata attachment step may need to be added depending on the analysis goals.

Control selection note:

- The orchestration scripts infer control label from `sample_id` conditions in the combined object (prefer `GFP`, else `EB`).
- You can override with `CONTROL_LABEL=<label>` when running downstream scripts.

---

## Step 4: Functional Enrichment

**Script:** `scripts/enrichment_analysis.py`

### Goal

Translate a list of gene names into biological meaning. "These 300 DEGs are enriched for neuronal differentiation genes" is more informative than listing 300 gene names.

### 4a: Over-Representation Analysis (ORA) via Enrichr

**Input:** The list of significant DEGs for each TF (from Step 3)

**Method:** Fisher's exact test / hypergeometric test. For each curated gene set (pathway), it asks: "If I randomly picked N genes from the genome, what's the probability that this many would belong to this pathway?"

**Gene set libraries tested:**
- `GO_Biological_Process_2023` — Gene Ontology terms like "neurogenesis", "cell cycle regulation", "apoptotic process". Hierarchically organized from broad to specific.
- `KEGG_2021_Human` — curated metabolic and signaling pathways like "Notch signaling pathway", "Wnt signaling pathway", "Oxidative phosphorylation".

**Example result:** If ASCL1's 200 DEGs contain 25 neurogenesis genes, and the genome has 180 neurogenesis genes out of ~20,000 total, ORA calculates whether 25/200 is significantly more than 180/20,000 (it is).

### 4b: Pre-ranked GSEA (Gene Set Enrichment Analysis)

**Input:** ALL genes ranked by logfoldchange (not just the significant ones)

**Why different from ORA?** ORA uses a hard cutoff (|logFC|>1, adj_p<0.05) and only considers genes that pass. GSEA uses the full ranked list and can detect **coordinated subtle shifts** — if 50 neurogenesis genes are all slightly upregulated (logFC=0.5 each, none passing the |logFC|>1 cutoff), ORA would miss this entirely but GSEA would detect it.

**Method:**
1. Rank all ~4,000 genes from most upregulated (top) to most downregulated (bottom)
2. For each gene set, walk down the ranked list:
   - Hit a gene IN the set → step up (weighted by the gene's logFC)
   - Hit a gene NOT in the set → step down (by a small amount)
3. The **enrichment score (ES)** = maximum deviation from zero during the walk
   - Large positive ES → gene set clusters at the top (upregulated by the TF)
   - Large negative ES → gene set clusters at the bottom (downregulated)
4. Statistical significance determined by 1,000 random permutations

### Why Both ORA and GSEA?

| | ORA (Enrichr) | GSEA (preranked) |
|---|---|---|
| Input | Significant DEGs only | All genes, ranked |
| Detects | Strong, clear enrichment | Subtle, coordinated shifts |
| Misses | Distributed effects below cutoff | Nothing (uses full list) |
| Speed | Fast (API call) | Slower (1000 permutations) |
| Best for | "What pathways are my top hits in?" | "Is this pathway coordinately regulated?" |

### Output

```
results/tf_atlas/enrichment/
  enrichr_ASCL1.csv                    # ORA results per TF
  enrichr_EOMES.csv
  ...
  gsea_preranked_ASCL1.csv             # GSEA results per TF
  ...
  enrichr_all_perturbations.csv        # Combined ORA table
  gsea_preranked_all_perturbations.csv # Combined GSEA table
  enrichment_summary_barplot.png       # Top terms across all TFs
  enrichment_dotplot.png               # TF x pathway grid
```

The **dotplot** is the most informative visualization: each dot represents one TF-pathway pair, dot size = number of overlapping genes, dot color = significance. At a glance you can see which TFs activate which pathways and compare across TFs.

---

## Scripts Reference

| Script | Purpose |
|---|---|
| `scripts/setup_and_run.sh` | One-command bootstrap: venv + download + full pipeline |
| `scripts/download_gse216481.py` | Download GEO tarball with progress + resume support |
| `scripts/build_tf_atlas_h5ad_from_mtx.py` | Convert 10x MTX triples → AnnData h5ad |
| `scripts/qc_preprocess.py` | QC filtering + normalization + HVGs + PCA/UMAP/Leiden |
| `scripts/run_tf_atlas_full_per_sample_nohup.sh` | Run Steps 1a-1f for all 30 samples (background) |
| `scripts/monitor_tf_atlas_full_per_sample.sh` | Terminal spinner to monitor the per-sample run |
| `scripts/consolidate_samples.py` | Merge per-sample h5ad files + re-cluster (Step 2) |
| `scripts/deg_analysis.py` | Wilcoxon + t-test DE per TF vs control (Step 3) |
| `scripts/enrichment_analysis.py` | Enrichr ORA + preranked GSEA (Step 4) |
| `scripts/demux_morf_barcodes.py` | Map TFmap cell barcodes to TF identities on perturb samples |
| `scripts/consolidate_perturb_demuxed.py` | Merge demuxed perturb samples + per-TF one-vs-rest DE |
| `scripts/map_to_reference.py` | Optional: map cells onto a reference atlas for cell-type annotation |
| `scripts/generate_tf_atlas_final_report.py` | Stitch per-sample QC images into a consolidated report |
| `scripts/run_tf_atlas_downstream.sh` | Run Steps 2-4 sequentially |
| `scripts/package_arxiv_submission.sh` | Compile the paper and create an arXiv-ready source bundle |

## arXiv Submission

To generate a clean submission bundle for arXiv, run:

```bash
bash scripts/package_arxiv_submission.sh
```

This recompiles the manuscript, refreshes `tf_atlas_analysis.bbl`, creates
`paper/arxiv_submission/`, and writes
`paper/tf_atlas_analysis_arxiv.tar.gz` for upload.

## Key Files
- Paper source: `paper/tf_atlas_analysis.tex` (compiled PDF: `tf_atlas_analysis.pdf`)
- Per-TF DEG summary: `results/tf_atlas/deg_per_tf/deg_summary_per_tf.csv`
- Condition-level enrichment: `results/tf_atlas/enrichment/`
- Per-TF enrichment: `results/tf_atlas/enrichment_per_tf/`
- TFmap (barcode→TF): `data/tf_atlas/raw/extracted/GSM6681047_180124_TFmap.csv.gz`

## Quick Reminders

- Accession to fetch: `GSE216481` (primary); reference: `GSE156793`
- Code DOI: `10.5281/zenodo.7466207`
- Keep the MORF barcode-ORF map from `source_materials/mmc2.xlsx` Table S1A alongside downstream metadata exports for reproducibility
