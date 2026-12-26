"""
Gene Expression Pipeline - GDS6000
Interscapular brown adipose tissue, mice on Normal vs High-fat diet.

Steps (per README):
1. Data loading & cleaning
2. Metadata assignment (diet / time point per GSM)
3. Normalization (log2 transform + z-score)
4. PCA
5. Differential expression (log2FC + Welch's t-test)
6. Volcano plot
7. Heatmap of top DE genes
"""

import re
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt
import seaborn as sns

SOFT_FILE = "GDS6000_full.soft"
FIGURES_DIR = "figures"

import os
os.makedirs(FIGURES_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Data Loading & Cleaning
# ---------------------------------------------------------------------------

def load_dataset_table(path):
    with open(path, "r") as f:
        lines = f.readlines()

    start = next(i for i, l in enumerate(lines) if
                 l.startswith("!dataset_table_begin")) + 1
    end = next(i for i, l in enumerate(lines) if
               l.startswith("!dataset_table_end"))
    table_lines = lines[start:end]

    header = table_lines[0].rstrip("\n").split("\t")
    rows = [l.rstrip("\n").split("\t") for l in table_lines[1:]]
    df = pd.DataFrame(rows, columns=header)
    return df


def parse_sample_descriptions(path):
    """Pull the '#GSMxxxxxxx = Value for ...' lines to recover
    diet/week metadata."""
    pattern = re.compile(r"^#(GSM\d+) = Value for \1: "
                         r".*?(Normal|High-fat) diet (\d+) weeks")
    metadata = {}
    with open(path, "r") as f:
        for line in f:
            m = pattern.match(line)
            if m:
                gsm, diet, week = m.groups()
                metadata[gsm] = {"diet": diet, "week": int(week)}
            if line.startswith("!dataset_table_begin"):
                break
    return metadata


raw = load_dataset_table(SOFT_FILE)
sample_meta = parse_sample_descriptions(SOFT_FILE)
gsm_cols = [c for c in raw.columns if c in sample_meta]

# Convert expression columns to numeric, drop rows that fail to parse
expr = raw[gsm_cols].apply(pd.to_numeric, errors="coerce")
expr.insert(0, "IDENTIFIER", raw["IDENTIFIER"])
expr = expr.dropna(subset=gsm_cols)

print(f"Loaded {expr.shape[0]} probes x {len(gsm_cols)} samples after "
      f"cleaning.")

# ---------------------------------------------------------------------------
# 2. Metadata Assignment
# ---------------------------------------------------------------------------

metadata = pd.DataFrame(sample_meta).T.loc[gsm_cols]
metadata.index.name = "GSM"
print("\nSample metadata:")
print(metadata)

# ---------------------------------------------------------------------------
# 3. Normalization: log2 transform (values are already log2-scale "transformed
# counts" per the platform, so this is a no-op safeguard) + per-gene z-score
# ---------------------------------------------------------------------------

expr_values = expr[gsm_cols]
expr_log2 = np.log2(expr_values) if expr_values.min().min() > 0 and \
    expr_values.max().max() > 50 else expr_values
zscored = expr_log2.sub(expr_log2.mean(axis=1), axis=0).div(
    expr_log2.std(axis=1), axis=0)
zscored = zscored.fillna(0)

# ---------------------------------------------------------------------------
# 4. PCA
# ---------------------------------------------------------------------------

pca = PCA(n_components=2)
pcs = pca.fit_transform(zscored.T.values)
pca_df = pd.DataFrame(pcs, columns=["PC1", "PC2"], index=gsm_cols)
pca_df = pca_df.join(metadata)

plt.figure(figsize=(7, 6))
sns.scatterplot(data=pca_df, x="PC1", y="PC2", hue="diet", style="diet", s=100)
plt.title("PCA of Brown Adipose Tissue Samples (Normal vs High-fat diet)")
plt.xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}% variance)")
plt.ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}% variance)")
plt.tight_layout()
plt.savefig(f"{FIGURES_DIR}/pca_plot.png", dpi=150)
plt.close()

# ---------------------------------------------------------------------------
# 5. Differential Expression Analysis: High-fat vs Normal diet
# ---------------------------------------------------------------------------

hf_samples = metadata[metadata["diet"] == "High-fat"].index.tolist()
nd_samples = metadata[metadata["diet"] == "Normal"].index.tolist()

hf_vals = expr_log2[hf_samples]
nd_vals = expr_log2[nd_samples]

log2fc = hf_vals.mean(axis=1) - nd_vals.mean(axis=1)
tstat, pval = stats.ttest_ind(hf_vals, nd_vals, axis=1, equal_var=False)

de = pd.DataFrame({
    "IDENTIFIER": expr["IDENTIFIER"].values,
    "log2FC": log2fc.values,
    "t_stat": tstat,
    "p_value": pval,
}).dropna(subset=["p_value"])

de["neg_log10_p"] = -np.log10(de["p_value"])
de = de.sort_values("p_value")

print("\nTop 10 differentially expressed genes (High-fat vs Normal diet):")
print(de.head(10).to_string(index=False))

# ---------------------------------------------------------------------------
# 6. Volcano Plot
# ---------------------------------------------------------------------------

de["significant"] = (de["p_value"] < 0.05) & (de["log2FC"].abs() > 0.5)

plt.figure(figsize=(8, 6))
sns.scatterplot(
    data=de, x="log2FC", y="neg_log10_p",
    hue="significant", palette={True: "red", False: "grey"},
    alpha=0.6, legend=False,
)
plt.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=1)
plt.axvline(0.5, color="black", linestyle="--", linewidth=1)
plt.axvline(-0.5, color="black", linestyle="--", linewidth=1)
plt.xlabel("log2 Fold Change (High-fat vs Normal)")
plt.ylabel("-log10(p-value)")
plt.title("Volcano Plot: High-fat vs Normal Diet")
plt.tight_layout()
plt.savefig(f"{FIGURES_DIR}/volcano_plot.png", dpi=150)
plt.close()

# ---------------------------------------------------------------------------
# 7. Heatmap of Top 50 DE Genes
# ---------------------------------------------------------------------------

top50_idx = de.head(50).index
top50_zscored = zscored.loc[top50_idx]
top50_zscored.index = de.loc[top50_idx, "IDENTIFIER"].values

sample_order = metadata.sort_values(["diet", "week"]).index.tolist()
col_colors = metadata.loc[sample_order, "diet"].map(
    {"Normal": "steelblue", "High-fat": "firebrick"})

g = sns.clustermap(
    top50_zscored[sample_order],
    col_cluster=False,
    col_colors=col_colors,
    cmap="vlag",
    figsize=(12, 10),
)
g.fig.suptitle("Top 50 Differentially Expressed Genes (Z-scored)", y=1.02)
g.savefig(f"{FIGURES_DIR}/heatmap_top50.png", dpi=150)

print(f"\nFigures written to ./{FIGURES_DIR}/: pca_plot.png, "
      f"volcano_plot.png, heatmap_top50.png")
