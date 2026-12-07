#!/usr/bin/env python3

"""
Investigate pancreatic marker expression specificity in GSE230403.

Uses validated raw-count AnnData expression data.
Processes observations in batches to limit memory use.

Outputs:
- Cell-level marker metrics
- Cell-type summaries
- Cell-type/sample summaries
- Marker detection and expression figures
- Marker-module heatmaps
- Markdown report
"""

from pathlib import Path
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import seaborn as sns
from scipy import sparse


# ============================================================
# 1. CONFIGURATION
# ============================================================

INPUT = Path(
    "data/processed/GSE230403/GSE230403_annotated.h5ad"
)

OUT = Path("results/pancreatic_marker_specificity")
FIG = Path("figures/pancreatic_marker_specificity")
DOC = Path("docs/11_gse230403_pancreatic_marker_specificity.md")

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
DOC.parent.mkdir(parents=True, exist_ok=True)

BATCH_SIZE = 512

PANELS = {
    "Progenitor": [
        "PDX1", "NKX6-1", "NKX2-2", "NEUROG3",
        "FOXA2", "GATA6", "HNF1B", "EPCAM"
    ],
    "Endocrine": [
        "INS", "GCG", "SST", "PPY"
    ],
    "Exocrine": [
        "CPA1", "PRSS1", "CTRB1", "AMY2A", "REG1A"
    ],
    "Ductal": [
        "KRT19", "SOX9", "EPCAM", "HNF1B"
    ],
}

ALL_GENES = list(dict.fromkeys(
    gene
    for panel in PANELS.values()
    for gene in panel
))

sns.set_theme(
    context="paper",
    style="white",
    font="DejaVu Sans",
    font_scale=1.0
)

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titleweight": "bold",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


# ============================================================
# 2. LOAD DATA AND IDENTIFY GENES
# ============================================================

print("========== LOAD ANNData ==========", flush=True)

adata = ad.read_h5ad(INPUT, backed="r")

print("Shape:", adata.shape, flush=True)

required_obs = [
    "geo_sample", "ucsc_sample", "barcode",
    "PCW", "Celltype", "nCount_RNA"
]

missing = [
    col for col in required_obs
    if col not in adata.obs.columns
]

if missing:
    raise ValueError(f"Missing observation columns: {missing}")

symbols = adata.var["gene_symbol"].astype(str).to_numpy()

gene_indices = {
    gene: np.flatnonzero(symbols == gene)
    for gene in ALL_GENES
}

availability = pd.DataFrame([
    {
        "gene": gene,
        "n_features": len(gene_indices[gene]),
        "available": len(gene_indices[gene]) > 0
    }
    for gene in ALL_GENES
])

availability.to_csv(
    OUT / "marker_availability.tsv",
    sep="\t",
    index=False
)

print("\nMarker availability:")
print(availability.to_string(index=False), flush=True)

missing_genes = availability.loc[
    ~availability["available"], "gene"
].tolist()

if missing_genes:
    print("\nWARNING: Missing genes:", missing_genes, flush=True)


# ============================================================
# 3. EXTRACT COUNTS IN BATCHES
# ============================================================

print("\n========== EXTRACT CELL-LEVEL COUNTS ==========", flush=True)

records = []

n_cells = adata.n_obs

for start in range(0, n_cells, BATCH_SIZE):

    end = min(start + BATCH_SIZE, n_cells)

    X = adata.X[start:end, :]

    if sparse.issparse(X):
        total_umi = np.asarray(X.sum(axis=1)).ravel()
    else:
        X = np.asarray(X)
        total_umi = X.sum(axis=1)

    batch_obs = adata.obs.iloc[start:end]

    marker_counts = {}

    for gene in ALL_GENES:

        idx = gene_indices[gene]

        if len(idx) == 0:
            marker_counts[gene] = np.zeros(end - start, dtype=np.int64)
            continue

        values = X[:, idx]

        if sparse.issparse(values):
            counts = np.asarray(values.sum(axis=1)).ravel()
        else:
            counts = np.asarray(values).sum(axis=1)

        marker_counts[gene] = counts.astype(np.int64)

    df = pd.DataFrame(marker_counts)

    df.insert(0, "total_umi", total_umi.astype(np.int64))
    df.insert(0, "cell_id", batch_obs.index.astype(str).to_numpy())
    df["geo_sample"] = batch_obs["geo_sample"].astype(str).to_numpy()
    df["ucsc_sample"] = batch_obs["ucsc_sample"].astype(str).to_numpy()
    df["celltype"] = batch_obs["Celltype"].astype(str).to_numpy()
    df["PCW"] = batch_obs["PCW"].astype(str).to_numpy()

    denominator = df["total_umi"].replace(0, np.nan)

    for panel, genes in PANELS.items():

        available_panel = [
            g for g in genes
            if g in df.columns and len(gene_indices[g]) > 0
        ]

        df[f"{panel.lower()}_genes_detected"] = (
            (df[available_panel] > 0).sum(axis=1)
            if available_panel
            else 0
        )

        df[f"{panel.lower()}_umi"] = (
            df[available_panel].sum(axis=1)
            if available_panel
            else 0
        )

        df[f"{panel.lower()}_umi_per_10k"] = (
            df[f"{panel.lower()}_umi"] / denominator * 10000
        )

        df[f"{panel.lower()}_at_least_1"] = (
            df[f"{panel.lower()}_genes_detected"] >= 1
        )

        df[f"{panel.lower()}_at_least_2"] = (
            df[f"{panel.lower()}_genes_detected"] >= 2
        )

    records.append(df)

    print(
        f"Processed {end}/{n_cells} cells",
        flush=True
    )

cell = pd.concat(records, ignore_index=True)

cell.to_csv(
    OUT / "cell_level_pancreatic_marker_metrics.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip"
)

print("\nCell-level table:", cell.shape, flush=True)


# ============================================================
# 4. INDIVIDUAL GENE SUMMARY
# ============================================================

print("\n========== INDIVIDUAL GENE SUMMARIES ==========", flush=True)

gene_records = []

for celltype, group in cell.groupby("celltype", observed=True):

    for gene in ALL_GENES:

        if gene not in group.columns or len(gene_indices[gene]) == 0:
            continue

        counts = group[gene].to_numpy()
        total = group["total_umi"].to_numpy()

        norm = np.divide(
            counts * 10000,
            total,
            out=np.zeros_like(counts, dtype=float),
            where=total > 0
        )

        positive = counts > 0

        gene_records.append({
            "celltype": celltype,
            "gene": gene,
            "n_cells": len(group),
            "n_positive": int(positive.sum()),
            "pct_positive": positive.mean() * 100,
            "mean_umi_per_10k_all_cells": norm.mean(),
            "median_umi_per_10k_all_cells": np.median(norm),
            "mean_umi_per_10k_positive_cells": (
                norm[positive].mean() if positive.any() else 0
            ),
            "median_umi_per_10k_positive_cells": (
                np.median(norm[positive]) if positive.any() else 0
            )
        })

gene_summary = pd.DataFrame(gene_records)

gene_summary.to_csv(
    OUT / "individual_gene_summary_by_celltype.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 5. MODULE SUMMARY BY CELL TYPE
# ============================================================

print("\n========== CELL-TYPE MODULE SUMMARIES ==========", flush=True)

module_records = []

for celltype, group in cell.groupby("celltype", observed=True):

    row = {
        "celltype": celltype,
        "n_cells": len(group)
    }

    for panel in PANELS:

        key = panel.lower()

        row[f"{key}_pct_at_least_1"] = (
            group[f"{key}_at_least_1"].mean() * 100
        )

        row[f"{key}_pct_at_least_2"] = (
            group[f"{key}_at_least_2"].mean() * 100
        )

        row[f"{key}_median_genes_detected"] = (
            group[f"{key}_genes_detected"].median()
        )

        row[f"{key}_median_umi_per_10k"] = (
            group[f"{key}_umi_per_10k"].median()
        )

        row[f"{key}_mean_umi_per_10k"] = (
            group[f"{key}_umi_per_10k"].mean()
        )

    module_records.append(row)

module_summary = pd.DataFrame(module_records)

module_summary.to_csv(
    OUT / "module_summary_by_celltype.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 6. CELL TYPE AND SAMPLE SUMMARY
# ============================================================

print("\n========== SAMPLE-LEVEL SUMMARIES ==========", flush=True)

sample_records = []

for (sample, celltype), group in cell.groupby(
    ["geo_sample", "celltype"],
    observed=True
):

    row = {
        "geo_sample": sample,
        "celltype": celltype,
        "n_cells": len(group)
    }

    for panel in PANELS:

        key = panel.lower()

        row[f"{key}_pct_at_least_1"] = (
            group[f"{key}_at_least_1"].mean() * 100
        )

        row[f"{key}_pct_at_least_2"] = (
            group[f"{key}_at_least_2"].mean() * 100
        )

        row[f"{key}_median_umi_per_10k"] = (
            group[f"{key}_umi_per_10k"].median()
        )

    sample_records.append(row)

sample_summary = pd.DataFrame(sample_records)

sample_summary.to_csv(
    OUT / "module_summary_by_sample_and_celltype.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 7. FIGURE 1: INDIVIDUAL GENE SPECIFICITY DOT PLOT
# ============================================================

print("\n========== FIGURE 1 ==========", flush=True)

gene_order = ALL_GENES

celltype_order = sorted(
    gene_summary["celltype"].unique()
)

plot_df = gene_summary.copy()

plot_df["celltype"] = pd.Categorical(
    plot_df["celltype"],
    categories=celltype_order,
    ordered=True
)

plot_df["gene"] = pd.Categorical(
    plot_df["gene"],
    categories=gene_order,
    ordered=True
)

fig, ax = plt.subplots(
    figsize=(15, 11),
    constrained_layout=True
)

scatter = ax.scatter(
    plot_df["gene"].cat.codes,
    plot_df["celltype"].cat.codes,
    s=12 + plot_df["pct_positive"] * 2.0,
    c=np.log1p(plot_df["mean_umi_per_10k_all_cells"]),
    cmap="viridis",
    alpha=0.9,
    edgecolors="none"
)

ax.set_xticks(range(len(gene_order)))
ax.set_xticklabels(
    gene_order,
    rotation=55,
    ha="right"
)

ax.set_yticks(range(len(celltype_order)))
ax.set_yticklabels(celltype_order)

ax.set_xlabel("Pancreatic marker genes")
ax.set_ylabel("Annotated cell population")
ax.set_title(
    "Pancreatic marker detection and expression across cell populations"
)

cbar = fig.colorbar(scatter, ax=ax, pad=0.02)
cbar.set_label("log(1 + mean normalised expression per 10,000 UMIs)")

for pct in [25, 50, 75]:
    ax.scatter([], [], s=12 + pct * 2, color="grey",
               label=f"{pct}% cells detected")

ax.legend(
    title="Detection frequency",
    bbox_to_anchor=(1.22, 0.5),
    loc="center left",
    frameon=False
)

fig.savefig(FIG / "figure1_marker_specificity.png", bbox_inches="tight")
fig.savefig(FIG / "figure1_marker_specificity.pdf", bbox_inches="tight")
fig.savefig(FIG / "figure1_marker_specificity.svg", bbox_inches="tight")
plt.close(fig)


# ============================================================
# 8. FIGURE 2: EXPRESSION DISTRIBUTIONS
# ============================================================

print("\n========== FIGURE 2 ==========", flush=True)

focus_types = [
    "Erythroblast",
    "Pancreatic Progenitor",
    "Alpha",
    "Beta",
    "Delta",
    "Acinar Immature",
    "Ductal Immature"
]

focus = cell[cell["celltype"].isin(focus_types)].copy()

modules = list(PANELS.keys())

fig, axes = plt.subplots(
    2, 2,
    figsize=(15, 10),
    constrained_layout=True
)

for ax, panel in zip(axes.flat, modules):

    key = panel.lower()
    y = f"{key}_umi_per_10k"

    sns.boxplot(
        data=focus,
        x="celltype",
        y=y,
        order=[x for x in focus_types if x in focus["celltype"].unique()],
        showfliers=False,
        color="lightgrey",
        width=0.65,
        ax=ax
    )

    ax.set_yscale("symlog", linthresh=0.1)
    ax.set_title(f"{panel} marker expression")
    ax.set_xlabel("")
    ax.set_ylabel("UMIs per 10,000 total UMIs")
    ax.tick_params(axis="x", rotation=45)

fig.suptitle(
    "Pancreatic marker-module expression in selected cell populations",
    fontsize=14,
    fontweight="bold"
)

fig.savefig(FIG / "figure2_expression_distributions.png", bbox_inches="tight")
fig.savefig(FIG / "figure2_expression_distributions.pdf", bbox_inches="tight")
fig.savefig(FIG / "figure2_expression_distributions.svg", bbox_inches="tight")
plt.close(fig)


# ============================================================
# 9. FIGURE 3: MODULE COHERENCE HEATMAP
# ============================================================

print("\n========== FIGURE 3 ==========", flush=True)

heatmap_data = module_summary.set_index("celltype")[
    [
        f"{panel.lower()}_pct_at_least_2"
        for panel in PANELS
    ]
]

heatmap_data.columns = list(PANELS.keys())

fig, ax = plt.subplots(
    figsize=(9, 11),
    constrained_layout=True
)

sns.heatmap(
    heatmap_data,
    cmap="mako",
    vmin=0,
    vmax=100,
    annot=True,
    fmt=".1f",
    linewidths=0.4,
    cbar_kws={"label": "Cells detecting at least 2 genes (%)"},
    ax=ax
)

ax.set_title(
    "Co-detection of multiple markers within pancreatic programmes"
)
ax.set_xlabel("Marker programme")
ax.set_ylabel("Annotated cell population")

fig.savefig(FIG / "figure3_module_coherence.png", bbox_inches="tight")
fig.savefig(FIG / "figure3_module_coherence.pdf", bbox_inches="tight")
fig.savefig(FIG / "figure3_module_coherence.svg", bbox_inches="tight")
plt.close(fig)


# ============================================================
# 10. FIGURE 4: SIX-SAMPLE CONSISTENCY
# ============================================================

print("\n========== FIGURE 4 ==========", flush=True)

sample_modules = [
    "progenitor",
    "endocrine",
    "exocrine",
    "ductal"
]

fig, axes = plt.subplots(
    2, 2,
    figsize=(16, 12),
    constrained_layout=True
)

for ax, key in zip(axes.flat, sample_modules):

    pivot = sample_summary.pivot(
        index="celltype",
        columns="geo_sample",
        values=f"{key}_pct_at_least_2"
    )

    sns.heatmap(
        pivot,
        cmap="mako",
        vmin=0,
        vmax=100,
        annot=True,
        fmt=".0f",
        linewidths=0.3,
        cbar_kws={"label": "Cells detecting at least 2 genes (%)"},
        ax=ax
    )

    ax.set_title(f"{key.capitalize()} programme")
    ax.set_xlabel("GEO sample")
    ax.set_ylabel("Cell population")

fig.suptitle(
    "Consistency of pancreatic marker programmes across six samples",
    fontsize=14,
    fontweight="bold"
)

fig.savefig(FIG / "figure4_sample_consistency.png", bbox_inches="tight")
fig.savefig(FIG / "figure4_sample_consistency.pdf", bbox_inches="tight")
fig.savefig(FIG / "figure4_sample_consistency.svg", bbox_inches="tight")
plt.close(fig)


# ============================================================
# 11. REPORT
# ============================================================

print("\n========== WRITE REPORT ==========", flush=True)

erythroblast = module_summary[
    module_summary["celltype"] == "Erythroblast"
]

if not erythroblast.empty:
    erythroblast = erythroblast.iloc[0]

lines = [
    "# Pancreatic marker expression specificity in GSE230403",
    "",
    "## Objective",
    "",
    "This analysis examines whether pancreatic marker detection in the",
    "GSE230403 fetal pancreas reference is specific to expected cell",
    "populations or is broadly distributed across annotated populations.",
    "",
    "## Dataset",
    "",
    f"- Total cells analysed: {len(cell):,}",
    f"- Annotated cell populations: {cell['celltype'].nunique()}",
    f"- GEO samples: {cell['geo_sample'].nunique()}",
    f"- Marker genes examined: {len(ALL_GENES)}",
    "",
    "## Marker programmes",
    ""
]

for panel, genes in PANELS.items():
    lines.append(f"- **{panel}:** {', '.join(genes)}")

lines += [
    "",
    "## Interpretation guidance",
    "",
    "Detection of one or more marker transcripts does not establish",
    "cell identity. Low-level counts may reflect background RNA,",
    "ambient transcripts, or other technical and biological effects.",
    "",
    "The percentage of cells with at least two detected genes is a",
    "descriptive co-detection measure, not proof of a coherent lineage",
    "programme. Expression magnitude and cell-type specificity must",
    "also be considered.",
    "",
    "Normalised expression is calculated as marker UMIs divided by",
    "total cell UMIs, multiplied by 10,000.",
    "",
    "The six samples represent three developmental stages with two",
    "samples per stage. Sample comparisons should not be interpreted",
    "as independent biological replication without considering the",
    "study design.",
    "",
    "## Erythroblast module summary",
    ""
]

if not erythroblast.empty:
    for panel in PANELS:
        key = panel.lower()
        lines.append(
            f"- {panel}: "
            f"{erythroblast[f'{key}_pct_at_least_2']:.2f}% "
            f"detect at least two markers; "
            f"median expression "
            f"{erythroblast[f'{key}_median_umi_per_10k']:.3f} "
            f"UMIs per 10,000."
        )

lines += [
    "",
    "## Outputs",
    "",
    "- `figure1_marker_specificity`: individual gene detection and expression",
    "- `figure2_expression_distributions`: module expression distributions",
    "- `figure3_module_coherence`: multi-marker detection heatmap",
    "- `figure4_sample_consistency`: sample-level comparison",
    "",
    "## Important limitation",
    "",
    "This analysis uses the deposited expression counts and available",
    "cell annotations. It cannot independently establish the cellular",
    "origin of low-abundance transcripts or prove ambient RNA contamination.",
    "Further investigation is required before assigning a cause to",
    "broad marker detection."
]

DOC.write_text("\n".join(lines) + "\n")

print("\n========== COMPLETE ==========", flush=True)
print("Cell-level metrics:", OUT)
print("Summary tables:", OUT)
print("Figures:", FIG)
print("Report:", DOC)
