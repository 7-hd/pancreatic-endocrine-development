#!/usr/bin/env python3

"""Investigate joint erythroid and pancreatic marker expression in GSE230403.

The analysis is diagnostic. Co-expression is not, by itself, proof of
doublets, contamination, or incorrect cell annotation.
"""

from pathlib import Path
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------
# Paths and settings
# ---------------------------------------------------------------------

ROOT = Path(__file__).resolve().parents[1]

INPUT = ROOT / "data/processed/GSE230403/GSE230403_annotated.h5ad"

OUT = ROOT / "results/pancreatic_signal_diagnostics"
FIG = ROOT / "figures/pancreatic_signal_diagnostics"
DOC = ROOT / "docs/13_gse230403_joint_erythroid_pancreatic_diagnostics.md"

BATCH_SIZE = 512

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
DOC.parent.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------
# Marker panels
# ---------------------------------------------------------------------

ERYTHROID = [
    "HBA1", "HBA2", "HBB", "HBG1", "HBG2",
    "GYPA", "GYPB", "ALAS2", "AHSP", "KLF1",
    "SLC4A1", "TFRC", "EPOR", "BPGM", "CA1",
]

PANCREATIC_MODULES = {
    "endocrine": ["INS", "GCG", "SST", "PPY"],
    "exocrine": ["CPA1", "PRSS1", "CTRB1", "AMY2A", "REG1A"],
    "progenitor": [
        "PDX1", "NKX6-1", "NKX2-2", "NEUROG3",
        "FOXA2", "GATA6", "HNF1B", "EPCAM",
    ],
    "ductal": ["KRT19", "SOX9", "EPCAM", "HNF1B"],
}

PANCREATIC_ALL = list(dict.fromkeys(
    gene for genes in PANCREATIC_MODULES.values() for gene in genes
))

ALL_MARKERS = list(dict.fromkeys(ERYTHROID + PANCREATIC_ALL))

PANCREATIC_PAIRS = [
    ("INS", "CPA1"),
    ("INS", "PRSS1"),
    ("GCG", "CPA1"),
    ("SST", "CPA1"),
    ("CPA1", "PRSS1"),
    ("INS", "GCG"),
    ("INS", "SST"),
    ("GCG", "SST"),
]


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

def as_dense_1d(values):
    """Convert sparse or dense row/column sums into a 1D NumPy array."""
    if sp.issparse(values):
        values = values.toarray()
    return np.asarray(values).reshape(-1)


def safe_numeric(series, index):
    if series is None:
        return pd.Series(np.nan, index=index, dtype=float)
    return pd.to_numeric(series, errors="coerce").reindex(index)


def write_tsv(frame, path):
    frame.to_csv(path, sep="\t", index=False)


def markdown_table(frame, max_rows=30):
    """Create Markdown without requiring the optional tabulate package."""
    if frame.empty:
        return "_No rows available._"

    shown = frame.head(max_rows).copy()
    columns = list(shown.columns)

    def clean(value):
        if pd.isna(value):
            return ""
        if isinstance(value, (float, np.floating)):
            return f"{value:.3f}"
        return str(value).replace("|", "\\|").replace("\n", " ")

    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |",
    ]

    for _, row in shown.iterrows():
        lines.append("| " + " | ".join(clean(row[c]) for c in columns) + " |")

    if len(frame) > max_rows:
        lines.append(f"\n_Showing {max_rows} of {len(frame)} rows._")

    return "\n".join(lines)


# ---------------------------------------------------------------------
# Open AnnData and inspect its structure
# ---------------------------------------------------------------------

print("=" * 72)
print("SCRIPT 17: JOINT ERYTHROID AND PANCREATIC EXPRESSION")
print("=" * 72)

if not INPUT.exists():
    raise FileNotFoundError(f"Input AnnData file not found: {INPUT}")

adata = ad.read_h5ad(INPUT, backed="r")

print(f"Input: {INPUT}")
print(f"Shape: {adata.n_obs:,} cells x {adata.n_vars:,} features")
print(f"Observation columns: {list(adata.obs.columns)}")

if "gene_symbol" not in adata.var.columns:
    raise KeyError("Expected adata.var['gene_symbol'] was not found.")

symbols = adata.var["gene_symbol"].astype("string").fillna("")
symbols = symbols.str.strip().str.upper()

# Keep all feature indices for each selected gene symbol. Some symbols
# occur more than once in the feature table, so their counts are summed.
gene_to_indices = {}
for gene in ALL_MARKERS:
    indices = np.flatnonzero(symbols.to_numpy() == gene)
    if len(indices):
        gene_to_indices[gene] = indices

available = set(gene_to_indices)
missing = sorted(set(ALL_MARKERS) - available)

print(f"Requested marker genes: {len(ALL_MARKERS)}")
print(f"Available marker genes: {len(available)}")
print(f"Missing marker genes: {missing if missing else 'None'}")

if not available:
    raise RuntimeError("None of the requested marker genes were found.")

# A single sorted list of feature indices is used for efficient extraction.
selected_feature_indices = np.unique(
    np.concatenate(list(gene_to_indices.values()))
)

feature_position = {
    int(feature_index): position
    for position, feature_index in enumerate(selected_feature_indices)
}

gene_to_positions = {
    gene: np.array(
        [feature_position[int(i)] for i in indices],
        dtype=int,
    )
    for gene, indices in gene_to_indices.items()
}


# ---------------------------------------------------------------------
# Process the matrix in batches
# ---------------------------------------------------------------------

obs = adata.obs.copy()
n_cells = adata.n_obs

cell_frames = []

print("\nProcessing cells in batches...")

for start in range(0, n_cells, BATCH_SIZE):
    end = min(start + BATCH_SIZE, n_cells)

    # Read a row batch from the backed matrix.
    block = adata.X[start:end, :]

    if not sp.issparse(block):
        block = sp.csr_matrix(block)
    else:
        block = block.tocsr()

    total_umi = as_dense_1d(block.sum(axis=1)).astype(float)

    # Extract only the selected marker features from this batch.
    marker_block = block[:, selected_feature_indices]
    if not sp.issparse(marker_block):
        marker_block = sp.csr_matrix(marker_block)
    else:
        marker_block = marker_block.tocsr()

    marker_values = {}

    for gene, positions in gene_to_positions.items():
        gene_values = marker_block[:, positions]
        marker_values[gene] = as_dense_1d(
            gene_values.sum(axis=1)
        ).astype(np.int64)

    batch_index = obs.index[start:end]
    result = pd.DataFrame(index=batch_index)

    # Basic cell metadata.
    for column in [
        "geo_sample", "ucsc_sample", "PCW", "Celltype",
        "Cluster", "annotation_match",
    ]:
        if column in obs.columns:
            result[column] = obs[column].iloc[start:end].to_numpy()

    if "Celltype" not in result.columns:
        raise KeyError("Expected adata.obs['Celltype'] was not found.")

    result["total_umi_matrix"] = total_umi

    if "nCount_RNA" in obs.columns:
        result["nCount_RNA"] = pd.to_numeric(
            obs["nCount_RNA"].iloc[start:end], errors="coerce"
        ).to_numpy()
    else:
        result["nCount_RNA"] = total_umi

    if "nFeature_RNA" in obs.columns:
        result["nFeature_RNA"] = pd.to_numeric(
            obs["nFeature_RNA"].iloc[start:end], errors="coerce"
        ).to_numpy()

    # Individual marker counts.
    for gene in ALL_MARKERS:
        result[f"{gene}_umi"] = marker_values.get(
            gene, np.zeros(end - start, dtype=np.int64)
        )

    # Erythroid module.
    erythroid_columns = [
        f"{gene}_umi" for gene in ERYTHROID
    ]
    result["erythroid_umi"] = result[erythroid_columns].sum(axis=1)
    result["erythroid_genes_detected"] = (
        result[erythroid_columns] > 0
    ).sum(axis=1)

    # Pancreatic modules.
    for module, genes in PANCREATIC_MODULES.items():
        columns = [f"{gene}_umi" for gene in genes]
        result[f"{module}_umi"] = result[columns].sum(axis=1)
        result[f"{module}_genes_detected"] = (
            result[columns] > 0
        ).sum(axis=1)

    pancreatic_columns = [
        f"{gene}_umi" for gene in PANCREATIC_ALL
    ]
    result["pancreatic_umi"] = result[pancreatic_columns].sum(axis=1)
    result["pancreatic_genes_detected"] = (
        result[pancreatic_columns] > 0
    ).sum(axis=1)

    # Relative marker burden. These are fractions of total observed UMIs.
    denominator = result["total_umi_matrix"].replace(0, np.nan)
    result["erythroid_fraction_total"] = (
        result["erythroid_umi"] / denominator
    )
    result["pancreatic_fraction_total"] = (
        result["pancreatic_umi"] / denominator
    )

    # Screening thresholds. These are operational thresholds, not
    # biological definitions of a doublet or a mixed cell.
    result["erythroid_supported"] = (
        (result["erythroid_umi"] >= 5)
        & (result["erythroid_genes_detected"] >= 3)
    )

    result["pancreatic_ge5"] = result["pancreatic_umi"] >= 5
    result["pancreatic_ge10"] = result["pancreatic_umi"] >= 10

    result["joint_erythroid_pancreatic_ge5"] = (
        result["erythroid_supported"] & result["pancreatic_ge5"]
    )
    result["joint_erythroid_pancreatic_ge10"] = (
        result["erythroid_supported"] & result["pancreatic_ge10"]
    )

    cell_frames.append(result.reset_index(names="cell_id"))

    if end % 5000 == 0 or end == n_cells:
        print(f"  Processed {end:,}/{n_cells:,} cells")

cells = pd.concat(cell_frames, ignore_index=True)

cell_path = OUT / "joint_erythroid_pancreatic_cell_metrics.tsv.gz"
cells.to_csv(cell_path, sep="\t", index=False, compression="gzip")

print(f"\nSaved cell-level metrics: {cell_path}")


# ---------------------------------------------------------------------
# Summaries by cell type
# ---------------------------------------------------------------------

summary_rows = []

for celltype, group in cells.groupby("Celltype", dropna=False):
    n = len(group)

    row = {
        "Celltype": celltype,
        "n_cells": n,
        "erythroid_supported_pct": (
            group["erythroid_supported"].mean() * 100
        ),
        "pancreatic_ge5_pct": group["pancreatic_ge5"].mean() * 100,
        "pancreatic_ge10_pct": group["pancreatic_ge10"].mean() * 100,
        "joint_ge5_pct": (
            group["joint_erythroid_pancreatic_ge5"].mean() * 100
        ),
        "joint_ge10_pct": (
            group["joint_erythroid_pancreatic_ge10"].mean() * 100
        ),
        "median_erythroid_umi": group["erythroid_umi"].median(),
        "median_pancreatic_umi": group["pancreatic_umi"].median(),
        "median_total_umi": group["total_umi_matrix"].median(),
        "median_nFeature_RNA": (
            group["nFeature_RNA"].median()
            if "nFeature_RNA" in group else np.nan
        ),
        "median_erythroid_fraction": (
            group["erythroid_fraction_total"].median()
        ),
        "median_pancreatic_fraction": (
            group["pancreatic_fraction_total"].median()
        ),
    }

    for module in PANCREATIC_MODULES:
        row[f"{module}_ge5_pct"] = (
            (group[f"{module}_umi"] >= 5).mean() * 100
        )
        row[f"{module}_ge10_pct"] = (
            (group[f"{module}_umi"] >= 10).mean() * 100
        )

    summary_rows.append(row)

summary = pd.DataFrame(summary_rows).sort_values(
    "joint_ge10_pct", ascending=False
)

summary_path = OUT / "joint_expression_summary_by_celltype.tsv"
write_tsv(summary, summary_path)


# ---------------------------------------------------------------------
# Erythroblast-specific burden and QC comparisons
# ---------------------------------------------------------------------

ery = cells[cells["Celltype"].astype(str) == "Erythroblast"].copy()

if ery.empty:
    warnings.warn("No cells annotated as Erythroblast were found.")

erythroblast_groups = (
    ery.groupby("joint_erythroid_pancreatic_ge10")
    .agg(
        n_cells=("cell_id", "size"),
        median_erythroid_umi=("erythroid_umi", "median"),
        median_pancreatic_umi=("pancreatic_umi", "median"),
        median_total_umi=("total_umi_matrix", "median"),
        median_nFeature_RNA=("nFeature_RNA", "median"),
        median_erythroid_fraction=("erythroid_fraction_total", "median"),
        median_pancreatic_fraction=("pancreatic_fraction_total", "median"),
    )
    .reset_index()
)

erythroblast_groups["group"] = erythroblast_groups[
    "joint_erythroid_pancreatic_ge10"
].map({
    True: "Erythroid-supported + pancreatic >=10 UMI",
    False: "All other erythroblasts",
})

erythroblast_groups_path = (
    OUT / "erythroblast_joint_signal_qc_comparison.tsv"
)
write_tsv(erythroblast_groups, erythroblast_groups_path)


# ---------------------------------------------------------------------
# Sample-level consistency
# ---------------------------------------------------------------------

sample_column = (
    "geo_sample" if "geo_sample" in cells.columns
    else "ucsc_sample" if "ucsc_sample" in cells.columns
    else None
)

if sample_column:
    sample_summary = (
        cells.groupby([sample_column, "Celltype"], dropna=False)
        .agg(
            n_cells=("cell_id", "size"),
            erythroid_supported_pct=(
                "erythroid_supported", lambda x: x.mean() * 100
            ),
            pancreatic_ge5_pct=(
                "pancreatic_ge5", lambda x: x.mean() * 100
            ),
            pancreatic_ge10_pct=(
                "pancreatic_ge10", lambda x: x.mean() * 100
            ),
            joint_ge5_pct=(
                "joint_erythroid_pancreatic_ge5",
                lambda x: x.mean() * 100,
            ),
            joint_ge10_pct=(
                "joint_erythroid_pancreatic_ge10",
                lambda x: x.mean() * 100,
            ),
            median_erythroid_umi=("erythroid_umi", "median"),
            median_pancreatic_umi=("pancreatic_umi", "median"),
            median_total_umi=("total_umi_matrix", "median"),
        )
        .reset_index()
    )

    sample_path = OUT / "joint_expression_summary_by_sample_celltype.tsv"
    write_tsv(sample_summary, sample_path)

    erythroblast_sample_summary = sample_summary[
        sample_summary["Celltype"].astype(str) == "Erythroblast"
    ].copy()

    erythroblast_sample_path = (
        OUT / "erythroblast_joint_signal_by_sample.tsv"
    )
    write_tsv(erythroblast_sample_summary, erythroblast_sample_path)
else:
    sample_summary = pd.DataFrame()
    erythroblast_sample_summary = pd.DataFrame()


# ---------------------------------------------------------------------
# High-count pairwise co-expression
# ---------------------------------------------------------------------

pair_rows = []

for celltype, group in cells.groupby("Celltype", dropna=False):
    for gene_a, gene_b in PANCREATIC_PAIRS:
        a = group[f"{gene_a}_umi"] >= 5
        b = group[f"{gene_b}_umi"] >= 5
        both = a & b

        pair_rows.append({
            "Celltype": celltype,
            "gene_a": gene_a,
            "gene_b": gene_b,
            "n_cells": len(group),
            "gene_a_ge5_pct": a.mean() * 100,
            "gene_b_ge5_pct": b.mean() * 100,
            "both_ge5_pct": both.mean() * 100,
            "both_ge5_n": int(both.sum()),
        })

pairwise = pd.DataFrame(pair_rows)
pairwise_path = OUT / "pancreatic_pairwise_coexpression_ge5_by_celltype.tsv"
write_tsv(pairwise, pairwise_path)


# ---------------------------------------------------------------------
# Selected erythroblast cell profiles
# ---------------------------------------------------------------------

if not ery.empty:
    selected_columns = [
        "cell_id", "geo_sample", "ucsc_sample", "PCW", "Celltype",
        "total_umi_matrix", "nFeature_RNA",
        "erythroid_umi", "erythroid_genes_detected",
        "pancreatic_umi", "pancreatic_genes_detected",
        "erythroid_fraction_total", "pancreatic_fraction_total",
        "endocrine_umi", "exocrine_umi", "progenitor_umi", "ductal_umi",
        "joint_erythroid_pancreatic_ge5",
        "joint_erythroid_pancreatic_ge10",
    ]
    selected_columns = [c for c in selected_columns if c in ery.columns]

    erythroblast_profiles = ery.sort_values(
        ["pancreatic_umi", "erythroid_umi"],
        ascending=False,
    )[selected_columns].copy()

    profiles_path = OUT / "erythroblast_highest_joint_marker_profiles.tsv"
    write_tsv(erythroblast_profiles.head(250), profiles_path)


# ---------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


# Figure 1: individual-cell erythroid vs pancreatic burden.
fig, ax = plt.subplots(figsize=(8, 6))

other = cells[cells["Celltype"].astype(str) != "Erythroblast"]
ax.scatter(
    other["erythroid_umi"],
    other["pancreatic_umi"],
    s=8,
    alpha=0.15,
    label="Other annotated cell types",
)
ax.scatter(
    ery["erythroid_umi"],
    ery["pancreatic_umi"],
    s=13,
    alpha=0.55,
    label="Erythroblast",
)

ax.axvline(5, linestyle="--", linewidth=0.8)
ax.axhline(5, linestyle="--", linewidth=0.8)
ax.set_xscale("symlog", linthresh=1)
ax.set_yscale("symlog", linthresh=1)
ax.set_xlabel("Erythroid marker UMIs per cell")
ax.set_ylabel("Pancreatic marker UMIs per cell")
ax.set_title("Joint erythroid and pancreatic marker burden")
ax.legend(frameon=False)
fig.tight_layout()

for suffix in ["png", "pdf", "svg"]:
    fig.savefig(FIG / f"figure5_joint_marker_burden.{suffix}")
plt.close(fig)


# Figure 2: QC distributions within erythroblasts.
if not ery.empty:
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))

    group_order = [False, True]
    labels = ["Other\nerythroblasts", "Joint signal\n(>=10 pancreatic UMIs)"]

    for ax, column, ylabel in [
        (axes[0], "total_umi_matrix", "Total UMIs"),
        (axes[1], "nFeature_RNA", "Detected genes"),
        (axes[2], "erythroid_umi", "Erythroid marker UMIs"),
    ]:
        data = [
            ery.loc[
                ery["joint_erythroid_pancreatic_ge10"] == value,
                column,
            ].dropna().to_numpy()
            for value in group_order
        ]
        ax.boxplot(data, tick_labels=labels, showfliers=False)
        ax.set_ylabel(ylabel)
        ax.tick_params(axis="x", labelsize=8)

    fig.suptitle(
        "QC characteristics of erythroblasts with and without "
        "higher pancreatic marker burden"
    )
    fig.tight_layout()

    for suffix in ["png", "pdf", "svg"]:
        fig.savefig(FIG / f"figure6_erythroblast_joint_signal_qc.{suffix}")
    plt.close(fig)


# Figure 3: sample-level joint signal among erythroblasts.
if not erythroblast_sample_summary.empty:
    plot_data = erythroblast_sample_summary.copy()
    plot_data[sample_column] = plot_data[sample_column].astype(str)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.bar(
        plot_data[sample_column],
        plot_data["joint_ge10_pct"],
    )
    ax.set_ylabel(
        "Erythroblasts with erythroid support and pancreatic >=10 UMIs (%)"
    )
    ax.set_xlabel("GEO sample")
    ax.set_title("Joint marker burden across erythroblast samples")
    ax.tick_params(axis="x", rotation=35)
    fig.tight_layout()

    for suffix in ["png", "pdf", "svg"]:
        fig.savefig(FIG / f"figure7_erythroblast_joint_signal_by_sample.{suffix}")
    plt.close(fig)


# ---------------------------------------------------------------------
# Documentation report
# ---------------------------------------------------------------------

ery_n = len(ery)

if ery_n:
    erythroid_supported_pct = ery["erythroid_supported"].mean() * 100
    joint5_pct = ery["joint_erythroid_pancreatic_ge5"].mean() * 100
    joint10_pct = ery["joint_erythroid_pancreatic_ge10"].mean() * 100
    pancreatic_ge5_pct = ery["pancreatic_ge5"].mean() * 100
    pancreatic_ge10_pct = ery["pancreatic_ge10"].mean() * 100
else:
    erythroid_supported_pct = joint5_pct = joint10_pct = np.nan
    pancreatic_ge5_pct = pancreatic_ge10_pct = np.nan

report = f"""# Joint erythroid and pancreatic marker expression in GSE230403

## Aim

This analysis examines whether pancreatic marker expression in cells annotated
as erythroblasts is concentrated in a subset of individual cells or is more
widely distributed. It also asks whether cells with both erythroid and
pancreatic marker signal have unusual total UMI counts or detected-gene counts.

## Data and approach

The analysis uses the existing GSE230403 AnnData object:

`data/processed/GSE230403/GSE230403_annotated.h5ad`

Raw count values were read in batches from the backed AnnData matrix.
Duplicate feature rows sharing a gene symbol were summed for the selected
marker genes.

The erythroid panel contained {len(ERYTHROID)} genes. The pancreatic panels
covered endocrine, exocrine, progenitor and ductal markers.

A cell was considered to have supporting erythroid signal for this diagnostic
when it had at least 5 erythroid-panel UMIs and at least 3 detected erythroid
genes. Pancreatic marker burden was separately examined at 5- and 10-UMI
thresholds.

These thresholds are operational screening criteria. They are not validated
cell-identity definitions and do not diagnose doublets.

## Erythroblast overview

- Number of annotated erythroblasts: {ery_n:,}
- Erythroblasts meeting the erythroid-support criterion: {erythroid_supported_pct:.2f}%
- Erythroblasts with at least 5 pancreatic-panel UMIs: {pancreatic_ge5_pct:.2f}%
- Erythroblasts with at least 10 pancreatic-panel UMIs: {pancreatic_ge10_pct:.2f}%
- Erythroblasts with erythroid support and at least 5 pancreatic-panel UMIs: {joint5_pct:.2f}%
- Erythroblasts with erythroid support and at least 10 pancreatic-panel UMIs: {joint10_pct:.2f}%

## Joint expression by annotated cell type

{markdown_table(summary, max_rows=40)}

## Erythroblast QC comparison

{markdown_table(erythroblast_groups, max_rows=10)}

## Erythroblast sample-level consistency

{markdown_table(erythroblast_sample_summary, max_rows=20)}

## Interpretation cautions

The analysis can establish whether marker counts occur in the same cell
barcodes and whether the signal is concentrated in a subset of cells.
It cannot, on its own, distinguish among ambient RNA, multiplets, annotation
problems, technical effects, or genuine biological expression.

High marker counts and co-expression should therefore be treated as evidence
that needs further investigation, not as proof of contamination or doublets.
Sample-level patterns also need cautious interpretation because there are only
two samples per developmental stage, and cells from one sample are not
independent biological replicates.

## Output files

- `results/pancreatic_signal_diagnostics/joint_erythroid_pancreatic_cell_metrics.tsv.gz`
- `results/pancreatic_signal_diagnostics/joint_expression_summary_by_celltype.tsv`
- `results/pancreatic_signal_diagnostics/erythroblast_joint_signal_qc_comparison.tsv`
- `results/pancreatic_signal_diagnostics/joint_expression_summary_by_sample_celltype.tsv`
- `results/pancreatic_signal_diagnostics/erythroblast_joint_signal_by_sample.tsv`
- `results/pancreatic_signal_diagnostics/pancreatic_pairwise_coexpression_ge5_by_celltype.tsv`
- `results/pancreatic_signal_diagnostics/erythroblast_highest_joint_marker_profiles.tsv`
- Figures 5–7 in `figures/pancreatic_signal_diagnostics/`
"""

DOC.write_text(report, encoding="utf-8")

print("\n" + "=" * 72)
print("KEY ERYTHROBLAST RESULTS")
print("=" * 72)
print(f"Number of erythroblasts: {ery_n:,}")
print(f"Erythroid-supported: {erythroid_supported_pct:.2f}%")
print(f"Pancreatic panel >=5 UMIs: {pancreatic_ge5_pct:.2f}%")
print(f"Pancreatic panel >=10 UMIs: {pancreatic_ge10_pct:.2f}%")
print(f"Joint erythroid + pancreatic >=5: {joint5_pct:.2f}%")
print(f"Joint erythroid + pancreatic >=10: {joint10_pct:.2f}%")

print("\nTop cell types by joint signal:")
display_columns = [
    "Celltype", "n_cells", "joint_ge5_pct", "joint_ge10_pct",
    "median_erythroid_umi", "median_pancreatic_umi",
]
print(summary[display_columns].head(15).to_string(index=False))

print("\nSaved:")
print(f"  {cell_path}")
print(f"  {summary_path}")
print(f"  {erythroblast_groups_path}")
print(f"  {DOC}")
print("\nScript 17 completed.")
adata.file.close()
