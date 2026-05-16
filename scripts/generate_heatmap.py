"""
Generate a TF-vs-pathway heatmap from per-TF enrichment results.

Reads enrichment data, filters to significant terms (Adjusted P-value < 0.05),
selects the top 20 most recurrent enriched terms, and produces a clustered
heatmap of -log10(Adjusted P-value) values.
"""

import os
os.environ["MPLBACKEND"] = "Agg"

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INPUT_CSV = os.path.join(BASE, "results/tf_atlas/enrichment_per_tf/enrichr_all_perturbations.csv")
OUT_FIG_PAPER = os.path.join(BASE, "paper/figures/fig6_tf_pathway_heatmap.png")
OUT_FIG_RESULTS = os.path.join(BASE, "results/tf_atlas/figures/perturb/tf_pathway_heatmap.png")

for p in (OUT_FIG_PAPER, OUT_FIG_RESULTS):
    os.makedirs(os.path.dirname(p), exist_ok=True)

# ---------------------------------------------------------------------------
# Load & filter
# ---------------------------------------------------------------------------
df = pd.read_csv(INPUT_CSV)
print(f"Total rows: {len(df)}")

df_sig = df[df["Adjusted P-value"] < 0.05].copy()
print(f"Rows with Adjusted P-value < 0.05: {len(df_sig)}")

# ---------------------------------------------------------------------------
# Identify top 20 most recurrent significant terms
# ---------------------------------------------------------------------------
term_counts = df_sig["Term"].value_counts()
top_terms = term_counts.head(20).index.tolist()
print(f"Top 20 terms (by recurrence across TFs):")
for i, t in enumerate(top_terms, 1):
    print(f"  {i:2d}. {t}  (n={term_counts[t]})")

# ---------------------------------------------------------------------------
# Build matrix
# ---------------------------------------------------------------------------
df_top = df_sig[df_sig["Term"].isin(top_terms)]

# Pivot: rows = Term, columns = perturbation (TF), values = -log10(adj p)
df_top = df_top.copy()
df_top["neg_log10_padj"] = -np.log10(df_top["Adjusted P-value"].clip(lower=1e-300))
df_top["neg_log10_padj"] = df_top["neg_log10_padj"].clip(upper=10)

matrix = df_top.pivot_table(
    index="Term", columns="perturbation", values="neg_log10_padj", aggfunc="max"
)

# Keep only the top terms in the order of recurrence (will be re-clustered)
matrix = matrix.loc[matrix.index.intersection(top_terms)]
# Fill NaN with 0 (non-significant)
matrix = matrix.fillna(0)

print(f"\nMatrix shape: {matrix.shape[0]} terms x {matrix.shape[1]} TFs")

# ---------------------------------------------------------------------------
# Shorten long term labels for readability
# ---------------------------------------------------------------------------
def shorten_label(label, max_len=60):
    """Trim GO ID from the end and truncate if needed."""
    # Remove trailing GO ID like (GO:0042981)
    if "(" in label:
        label = label[:label.rfind("(")].strip()
    if len(label) > max_len:
        label = label[:max_len - 3] + "..."
    return label

matrix.index = [shorten_label(t) for t in matrix.index]

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
# Determine figure size based on matrix dimensions
n_rows, n_cols = matrix.shape
fig_w = max(8, 1.0 + n_cols * 0.55)
fig_h = max(6, 1.0 + n_rows * 0.45)

g = sns.clustermap(
    matrix,
    cmap="YlOrRd",
    vmin=0,
    vmax=10,
    figsize=(fig_w, fig_h),
    linewidths=0.3,
    linecolor="white",
    dendrogram_ratio=(0.08, 0.08),
    cbar_pos=(0.02, 0.82, 0.03, 0.15),
    cbar_kws={"label": "$-\\log_{10}$(Adj. P-value)", "orientation": "vertical"},
    xticklabels=True,
    yticklabels=True,
    method="average",
    metric="euclidean",
)

# Style adjustments for publication quality
g.ax_heatmap.set_xlabel("Transcription Factor", fontsize=11, labelpad=8)
g.ax_heatmap.set_ylabel("")
g.ax_heatmap.tick_params(axis="x", labelsize=8, rotation=90)
g.ax_heatmap.tick_params(axis="y", labelsize=8, rotation=0)

g.fig.suptitle(
    "TF-vs-Pathway Enrichment Heatmap (top 20 recurrent terms, Adj. P < 0.05)",
    fontsize=12, fontweight="bold", y=1.02
)

plt.tight_layout()

# Save
g.savefig(OUT_FIG_PAPER, dpi=150, bbox_inches="tight", facecolor="white")
g.savefig(OUT_FIG_RESULTS, dpi=150, bbox_inches="tight", facecolor="white")

print(f"\nSaved: {OUT_FIG_PAPER}")
print(f"Saved: {OUT_FIG_RESULTS}")
