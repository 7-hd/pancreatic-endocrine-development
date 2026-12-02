#!/usr/bin/env python3

"""
Analysis 12
Quantify erythroid-associated expression in annotated human fetal
pancreatic cell populations in GSE230403.

Uses original sparse UMI counts, processes the matrix in chunks,
and aggregates duplicate gene symbols before calculating marker metrics.
"""

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns


# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

INPUT = Path("data/processed/GSE230403/GSE230403_annotated.h5ad")

RESULTS = Path("results/erythroid_reference")
FIGURES = Path("figures/erythroid_reference")
DOCS = Path("docs")

for directory in [RESULTS, FIGURES, DOCS]:
    directory.mkdir(parents=True, exist_ok=True)

CHUNK_SIZE = 2048

HAEMOGLOBIN = [
    "HBG2", "HBG1", "HBA1", "HBA2",
    "HBB", "HBD", "HBE1"
]

OTHER_ERYTHROID = [
    "GYPA", "GYPB", "ALAS2", "SLC4A1", "AHSP",
    "KLF1", "TFRC", "EPOR", "BPGM", "CA1"
]

MARKERS = HAEMOGLOBIN + OTHER_ERYTHROID

sns.set_theme(style="whitegrid", context="notebook")


# ============================================================
# 2. LOAD DATA AND PREPARE GENE INDEX
# ============================================================

print("\n========== ANALYSIS 12: ERYTHROID EXPRESSION MAGNITUDE ==========")

if not INPUT.exists():
    raise FileNotFoundError(f"Input file not found: {INPUT}")

print("\nLoading AnnData in backed mode...")
adata = ad.read_h5ad(INPUT, backed="r")

print("Dataset shape:", adata.shape)
print("Expression dtype:", adata.X.dtype)

if "gene_symbol" not in adata.var.columns:
    raise ValueError("gene_symbol column is missing from adata.var")

if "Celltype" not in adata.obs.columns:
    raise ValueError("Celltype column is missing from adata.obs")

gene_symbols = adata.var["gene_symbol"].astype(str).to_numpy()

# Map each marker symbol to all corresponding feature columns.
# This preserves counts when multiple Ensembl features share a symbol.
marker_indices = {}

for marker in MARKERS:
    indices = np.flatnonzero(gene_symbols == marker)

    if len(indices) == 0:
        raise ValueError(f"Required marker not found: {marker}")

    marker_indices[marker] = indices

    if len(indices) > 1:
        print(f"Duplicate symbol aggregated: {marker} ({len(indices)} features)")

# Concatenate marker feature indices and remember their positions.
selected_indices = []
marker_slices = {}

offset = 0

for marker in MARKERS:
    indices = marker_indices[marker]
    selected_indices.extend(indices.tolist())

    marker_slices[marker] = (offset, offset + len(indices))
    offset += len(indices)

selected_indices = np.asarray(selected_indices, dtype=np.int64)

print("Marker genes:", len(MARKERS))
print("Selected feature columns:", len(selected_indices))


# ============================================================
# 3. PROCESS SPARSE COUNTS IN CHUNKS
# ============================================================

print("\nExtracting marker counts in chunks...")

n_cells = adata.n_obs

cell_parts = []

for start in range(0, n_cells, CHUNK_SIZE):

    end = min(start + CHUNK_SIZE, n_cells)

    print(f"Processing cells {start:,} to {end:,} of {n_cells:,}")

    # Read one row block from the backed sparse matrix.
    block = adata.X[start:end, :]

    if not sparse.issparse(block):
        block = sparse.csr_matrix(block)

    # Total original RNA UMI counts per cell.
    total_umi = np.asarray(block.sum(axis=1)).ravel().astype(np.float64)

    # Extract only the marker features for this chunk.
    marker_block = block[:, selected_indices].toarray()

    # Aggregate duplicate feature columns by gene symbol.
    counts = np.zeros(
        (end - start, len(MARKERS)),
        dtype=np.int64
    )

    for marker_position, marker in enumerate(MARKERS):
        left, right = marker_slices[marker]
        counts[:, marker_position] = marker_block[:, left:right].sum(axis=1)

    obs_chunk = adata.obs.iloc[start:end].copy()

    part = pd.DataFrame(
        counts,
        columns=[f"count_{marker}" for marker in MARKERS]
    )

    part.insert(0, "cell_id", adata.obs_names[start:end].astype(str).to_numpy())

    for column in [
        "geo_sample",
        "ucsc_sample",
        "Celltype",
        "PCW",
        "annotation_match"
    ]:
        if column in obs_chunk.columns:
            part[column] = obs_chunk[column].to_numpy()

    part["total_umi"] = total_umi

    cell_parts.append(part)

    del block, marker_block, counts, part, obs_chunk


cells = pd.concat(cell_parts, ignore_index=True)
del cell_parts

print("\nExtracted cell profiles:", len(cells))


# ============================================================
# 4. CALCULATE CELL-LEVEL METRICS
# ============================================================

HB_COLUMNS = [f"count_{gene}" for gene in HAEMOGLOBIN]
OTHER_COLUMNS = [f"count_{gene}" for gene in OTHER_ERYTHROID]

cells["haemoglobin_umi"] = cells[HB_COLUMNS].sum(axis=1)
cells["other_erythroid_umi"] = cells[OTHER_COLUMNS].sum(axis=1)

cells["total_erythroid_marker_umi"] = (
    cells["haemoglobin_umi"] + cells["other_erythroid_umi"]
)

cells["n_haemoglobin_genes"] = (cells[HB_COLUMNS] > 0).sum(axis=1)
cells["n_other_erythroid_genes"] = (cells[OTHER_COLUMNS] > 0).sum(axis=1)

cells["any_haemoglobin"] = cells["n_haemoglobin_genes"] >= 1
cells["at_least_2_haemoglobin"] = cells["n_haemoglobin_genes"] >= 2
cells["at_least_3_haemoglobin"] = cells["n_haemoglobin_genes"] >= 3

cells["any_other_erythroid"] = cells["n_other_erythroid_genes"] >= 1
cells["at_least_2_other_erythroid"] = cells["n_other_erythroid_genes"] >= 2
cells["at_least_3_other_erythroid"] = cells["n_other_erythroid_genes"] >= 3

cells["both_groups_at_least_2"] = (
    cells["at_least_2_haemoglobin"] &
    cells["at_least_2_other_erythroid"]
)

# Avoid division by zero.
denominator = cells["total_umi"].replace(0, np.nan)

cells["haemoglobin_umi_per_10k"] = (
    cells["haemoglobin_umi"] / denominator * 10000
)

cells["other_erythroid_umi_per_10k"] = (
    cells["other_erythroid_umi"] / denominator * 10000
)

cells["total_erythroid_umi_per_10k"] = (
    cells["total_erythroid_marker_umi"] / denominator * 10000
)

cells["log1p_total_erythroid_umi_per_10k"] = np.log1p(
    cells["total_erythroid_umi_per_10k"]
)

# Retain all cells in the cell-level output, but use annotated cells
# for cell-type-specific comparisons.
annotated = cells[
    cells["Celltype"].notna() &
    cells["ucsc_sample"].notna()
].copy()

print("All cells:", len(cells))
print("Annotated cells:", len(annotated))
print("Unannotated cells:", len(cells) - len(annotated))

cells.to_csv(
    RESULTS / "erythroid_cell_level_expression_metrics.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip"
)


# ============================================================
# 5. SUMMARISE BY CELL TYPE AND BY SAMPLE
# ============================================================

def summarise_groups(data, group_columns):

    grouped = data.groupby(
        group_columns,
        observed=True,
        dropna=False
    )

    summary = grouped.agg(
        n_cells=("cell_id", "size"),

        mean_haemoglobin_genes=("n_haemoglobin_genes", "mean"),
        mean_other_erythroid_genes=("n_other_erythroid_genes", "mean"),

        pct_any_haemoglobin=("any_haemoglobin", "mean"),
        pct_at_least_2_haemoglobin=("at_least_2_haemoglobin", "mean"),
        pct_at_least_3_haemoglobin=("at_least_3_haemoglobin", "mean"),

        pct_any_other_erythroid=("any_other_erythroid", "mean"),
        pct_at_least_2_other_erythroid=("at_least_2_other_erythroid", "mean"),
        pct_at_least_3_other_erythroid=("at_least_3_other_erythroid", "mean"),

        pct_both_groups_at_least_2=("both_groups_at_least_2", "mean"),

        median_haemoglobin_umi=("haemoglobin_umi", "median"),
        median_other_erythroid_umi=("other_erythroid_umi", "median"),
        median_total_erythroid_marker_umi=("total_erythroid_marker_umi", "median"),

        median_haemoglobin_umi_per_10k=("haemoglobin_umi_per_10k", "median"),
        median_other_erythroid_umi_per_10k=("other_erythroid_umi_per_10k", "median"),
        median_total_erythroid_umi_per_10k=("total_erythroid_umi_per_10k", "median"),

        median_total_umi=("total_umi", "median")
    ).reset_index()

    percentage_columns = [
        column for column in summary.columns
        if column.startswith("pct_")
    ]

    summary[percentage_columns] *= 100

    return summary


print("\nSummarising by cell type...")

celltype_summary = summarise_groups(
    annotated,
    ["Celltype"]
)

celltype_summary = celltype_summary.sort_values(
    "pct_both_groups_at_least_2",
    ascending=False
)

celltype_summary.to_csv(
    RESULTS / "erythroid_expression_magnitude_by_celltype.tsv",
    sep="\t",
    index=False
)

print("\nSummarising by cell type and sample...")

sample_summary = summarise_groups(
    annotated,
    ["Celltype", "ucsc_sample"]
)

sample_summary.to_csv(
    RESULTS / "erythroid_expression_magnitude_by_celltype_sample.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 6. GENE-LEVEL EXPRESSION SUMMARIES
# ============================================================

print("\nCalculating gene-level detection and expression summaries...")

id_columns = ["cell_id", "Celltype", "ucsc_sample"]

long = annotated[id_columns + [f"count_{g}" for g in MARKERS]].melt(
    id_vars=id_columns,
    var_name="marker_gene",
    value_name="raw_umi"
)

long["marker_gene"] = long["marker_gene"].str.replace(
    "count_", "", regex=False
)

gene_summary = long.groupby(
    ["Celltype", "marker_gene"],
    observed=True
).agg(
    n_cells=("cell_id", "size"),
    n_positive=("raw_umi", lambda x: int((x > 0).sum())),
    mean_raw_umi=("raw_umi", "mean"),
    median_raw_umi=("raw_umi", "median")
).reset_index()

gene_summary["pct_positive"] = (
    gene_summary["n_positive"] / gene_summary["n_cells"] * 100
)

gene_summary.to_csv(
    RESULTS / "erythroid_gene_expression_magnitude_by_celltype.tsv",
    sep="\t",
    index=False
)

sample_gene_summary = long.groupby(
    ["Celltype", "ucsc_sample", "marker_gene"],
    observed=True
).agg(
    n_cells=("cell_id", "size"),
    n_positive=("raw_umi", lambda x: int((x > 0).sum())),
    mean_raw_umi=("raw_umi", "mean"),
    median_raw_umi=("raw_umi", "median")
).reset_index()

sample_gene_summary["pct_positive"] = (
    sample_gene_summary["n_positive"] /
    sample_gene_summary["n_cells"] * 100
)

sample_gene_summary.to_csv(
    RESULTS / "erythroid_gene_expression_magnitude_by_celltype_sample.tsv",
    sep="\t",
    index=False
)

del long


# ============================================================
# 7. FIGURE 1: COORDINATED MARKER EXPRESSION
# ============================================================

print("\nCreating co-expression heatmap...")

heatmap_columns = [
    "pct_at_least_2_haemoglobin",
    "pct_at_least_2_other_erythroid",
    "pct_both_groups_at_least_2"
]

heatmap_data = celltype_summary.set_index("Celltype")[heatmap_columns]

heatmap_data = heatmap_data.rename(columns={
    "pct_at_least_2_haemoglobin": ">=2 haemoglobin genes",
    "pct_at_least_2_other_erythroid": ">=2 other erythroid genes",
    "pct_both_groups_at_least_2": "Both groups >=2 genes"
})

heatmap_data = heatmap_data.sort_values(
    "Both groups >=2 genes",
    ascending=False
)

plt.figure(figsize=(10, max(8, len(heatmap_data) * 0.32)))

sns.heatmap(
    heatmap_data,
    annot=True,
    fmt=".1f",
    cmap="viridis",
    vmin=0,
    vmax=100,
    linewidths=0.3,
    cbar_kws={"label": "Cells positive (%)"}
)

plt.title("Erythroid marker co-expression by annotated cell type")
plt.xlabel("Expression criterion")
plt.ylabel("Cell type")
plt.tight_layout()

plt.savefig(
    FIGURES / "erythroid_coexpression_magnitude_by_celltype.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close()


# ============================================================
# 8. FIGURE 2: NORMALISED ERYTHROID MARKER BURDEN
# ============================================================

print("\nCreating marker burden distribution plot...")

non_erythroblast = celltype_summary[
    celltype_summary["Celltype"] != "Erythroblast"
].copy()

selected_types = non_erythroblast.nlargest(
    12,
    "median_total_erythroid_umi_per_10k"
)["Celltype"].tolist()

if "Erythroblast" in annotated["Celltype"].astype(str).unique():
    selected_types.append("Erythroblast")

plot_data = annotated[
    annotated["Celltype"].isin(selected_types)
].copy()

order = (
    plot_data.groupby("Celltype", observed=True)
    ["total_erythroid_umi_per_10k"]
    .median()
    .sort_values()
    .index.tolist()
)

plt.figure(figsize=(13, 7))

sns.boxplot(
    data=plot_data,
    x="Celltype",
    y="total_erythroid_umi_per_10k",
    order=order,
    showfliers=False
)

plt.yscale("symlog", linthresh=0.1)
plt.xticks(rotation=55, ha="right")
plt.ylabel("Erythroid marker UMI per 10,000 total UMIs")
plt.xlabel("Cell type")
plt.title("Erythroid-associated expression burden across cell types")
plt.tight_layout()

plt.savefig(
    FIGURES / "erythroid_marker_burden_by_celltype.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close()


# ============================================================
# 9. FIGURE 3: SAMPLE-SPECIFIC CO-EXPRESSION
# ============================================================

print("\nCreating sample-specific co-expression heatmap...")

sample_plot = sample_summary[
    sample_summary["n_cells"] >= 30
].copy()

sample_pivot = sample_plot.pivot(
    index="Celltype",
    columns="ucsc_sample",
    values="pct_both_groups_at_least_2"
)

sample_pivot = sample_pivot.reindex(
    celltype_summary["Celltype"].tolist()
)

plt.figure(figsize=(11, max(8, len(sample_pivot) * 0.32)))

sns.heatmap(
    sample_pivot,
    annot=True,
    fmt=".1f",
    cmap="magma",
    vmin=0,
    vmax=100,
    linewidths=0.3,
    cbar_kws={"label": "Cells positive (%)"}
)

plt.title("Sample-specific coordinated erythroid marker expression")
plt.xlabel("Sample")
plt.ylabel("Cell type")
plt.tight_layout()

plt.savefig(
    FIGURES / "erythroid_coexpression_across_samples.png",
    dpi=300,
    bbox_inches="tight"
)
plt.close()


# ============================================================
# 10. WRITE MARKDOWN REPORT
# ============================================================

def markdown_table(data, columns, digits=2):
    display = data[columns].copy()

    for column in display.select_dtypes(include="number").columns:
        display[column] = display[column].map(
            lambda value: (
                f"{value:.{digits}f}"
                if pd.notna(value)
                else ""
            )
        )

    headers = list(display.columns)

    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |"
    ]

    for _, row in display.iterrows():
        lines.append(
            "| " + " | ".join(str(value) for value in row) + " |"
        )

    return "\n".join(lines)


erythroblast_summary = celltype_summary[
    celltype_summary["Celltype"] == "Erythroblast"
]

top_nonerythroblast = (
    celltype_summary[
        celltype_summary["Celltype"] != "Erythroblast"
    ]
    .sort_values(
        "median_total_erythroid_umi_per_10k",
        ascending=False
    )
    .head(10)
)

report = f"""# Quantifying Erythroid-Associated Expression in GSE230403

## 1. Purpose

This analysis quantifies the magnitude and coordination of erythroid-associated
gene expression in annotated human fetal pancreatic cell populations.

It is a supporting dataset-characterisation analysis for the main project:

**Robustness of Inferred Pancreatic Endocrine Developmental Trajectories
Across Computational and Sampling Conditions.**

The analysis investigates whether erythroid-associated expression outside
annotated erythroblasts is isolated or coordinated across multiple marker genes.

## 2. Dataset and expression measurements

- Input: `{INPUT}`
- Total cells: {len(cells):,}
- Annotated cells: {len(annotated):,}
- Unannotated cells: {len(cells) - len(annotated):,}
- Samples: {annotated['ucsc_sample'].nunique()}
- Expression data: original sparse int32 UMI counts
- Processing: chunked extraction from the backed AnnData matrix

Duplicate Ensembl features sharing a gene symbol were aggregated before
marker counts were calculated.

## 3. Marker groups

**Haemoglobin genes:** {", ".join(HAEMOGLOBIN)}

**Other erythroid-associated genes:** {", ".join(OTHER_ERYTHROID)}

For each cell, the analysis calculated raw marker UMI counts, the number of
detected genes in each marker group, and marker UMI counts per 10,000 total UMIs.

## 4. Erythroblast reference

{markdown_table(
    erythroblast_summary,
    [
        "n_cells",
        "pct_at_least_2_haemoglobin",
        "pct_at_least_2_other_erythroid",
        "pct_both_groups_at_least_2",
        "median_total_erythroid_umi_per_10k"
    ]
) if len(erythroblast_summary) else "No annotated erythroblast population found."}

## 5. Non-erythroblast populations with the highest marker burden

These populations are ranked by median erythroid-associated marker UMI
counts per 10,000 total UMIs.

{markdown_table(
    top_nonerythroblast,
    [
        "Celltype",
        "n_cells",
        "pct_at_least_2_haemoglobin",
        "pct_at_least_2_other_erythroid",
        "pct_both_groups_at_least_2",
        "median_total_erythroid_umi_per_10k"
    ]
) if len(top_nonerythroblast) else "No non-erythroblast populations available."}

## 6. Interpretation and limitations

Detection of multiple haemoglobin genes does not, by itself, establish
erythroid cell identity.

Likewise, detection of multiple other erythroid-associated genes does not
prove that a pancreatic cell has adopted an erythroid transcriptional identity.

The combined criterion requiring at least two genes from each marker group
is a descriptive measure of coordinated expression, not a validated
cell-identity classifier.

Potential explanations for marker detection outside erythroblasts include:

- Ambient RNA.
- Doublets or multiplets.
- Biological expression in non-erythroid cells.
- Phagocytosed cellular material.
- Other sample-processing or technical effects.

The analysis uses raw counts and library-size-normalised marker burden.
Normalisation does not eliminate differences in RNA capture or cell
composition between samples.

GSE230403 is a single-nucleus RNA-sequencing dataset. It should not be
assumed to have the same capture characteristics as the whole-cell
GSE197064 dataset.

The six samples are not six independent studies. Sample-level consistency
is descriptive and should not be interpreted as independent biological
replication without further information about the experimental design.

## 7. Outputs

### Tables

- `erythroid_cell_level_expression_metrics.tsv.gz`
- `erythroid_expression_magnitude_by_celltype.tsv`
- `erythroid_expression_magnitude_by_celltype_sample.tsv`
- `erythroid_gene_expression_magnitude_by_celltype.tsv`
- `erythroid_gene_expression_magnitude_by_celltype_sample.tsv`

### Figures

- `erythroid_coexpression_magnitude_by_celltype.png`
- `erythroid_marker_burden_by_celltype.png`
- `erythroid_coexpression_across_samples.png`

## 8. Relevance to the main research question

This analysis helps characterise cell populations before trajectory
reconstruction and provides evidence for evaluating the sensitivity of
cell-population composition to marker-based interpretation.

It does not change the original project research question or title.
"""

report_path = DOCS / "09_gse230403_erythroid_expression_magnitude.md"
report_path.write_text(report, encoding="utf-8")


# ============================================================
# 11. FINAL OUTPUT SUMMARY
# ============================================================

print("\n========== ERYTHROBLAST REFERENCE SUMMARY ==========")

if len(erythroblast_summary):
    print(
        erythroblast_summary[
            [
                "n_cells",
                "pct_at_least_2_haemoglobin",
                "pct_at_least_2_other_erythroid",
                "pct_both_groups_at_least_2",
                "median_total_erythroid_umi_per_10k"
            ]
        ].to_string(index=False)
    )

print("\n========== TOP NON-ERYTHROBLAST POPULATIONS ==========")

print(
    top_nonerythroblast[
        [
            "Celltype",
            "n_cells",
            "pct_both_groups_at_least_2",
            "median_total_erythroid_umi_per_10k"
        ]
    ].to_string(index=False)
)

print("\n========== OUTPUTS ==========")

for path in sorted(RESULTS.glob("erythroid_*")):
    print("TABLE:", path)

for path in sorted(FIGURES.glob("erythroid_*")):
    print("FIGURE:", path)

print("DOCUMENT:", report_path)

adata.file.close()

print("\nANALYSIS 12 COMPLETED SUCCESSFULLY")
