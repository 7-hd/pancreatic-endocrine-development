#!/usr/bin/env python3
"""
Compare expanded erythroid and pancreatic marker programmes in GSM5907968
with annotated cell populations in GSE230403.

The analysis is descriptive. Marker expression alone does not establish
cell identity or lineage.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import matplotlib.pyplot as plt

from scipy.sparse import csr_matrix


# ============================================================
# PATHS
# ============================================================

PRIMARY_MATRIX = Path(
    "data/processed/GSE197064/"
    "GSM5907968_151820_final_matrix.csv.gz"
)

PRIMARY_GROUPS = Path(
    "results/quality_control/"
    "GSM5907968_transcriptome_group_assignments.tsv"
)

REFERENCE_H5AD = Path(
    "data/processed/GSE230403/"
    "GSE230403_annotated.h5ad"
)

OUT = Path("results/erythroid_identity")
FIG = Path("figures/erythroid_identity")
DOCS = Path("docs")

for directory in (OUT, FIG, DOCS):
    directory.mkdir(parents=True, exist_ok=True)


# ============================================================
# MARKER DEFINITIONS
# ============================================================

ERYTHROID = [
    "HBG2", "HBG1", "HBA1", "HBA2", "HBB", "HBD", "HBE1",
    "GYPA", "GYPB", "GYPC", "ALAS2", "AHSP", "SLC25A37",
    "BLVRB", "FECH", "GATA1", "KLF1", "SLC4A1", "TFRC",
    "BNIP3L", "HBM"
]

PANCREATIC_PROGENITOR = [
    "PDX1", "NKX6-1", "NKX2-2", "NEUROG3",
    "FOXA2", "GATA6", "HNF1B", "EPCAM"
]

ENDOCRINE = ["INS", "GCG", "SST", "PPY"]

EXOCRINE = ["CPA1", "PRSS1", "CTRB1", "AMY2A", "REG1A"]

DUCTAL = ["KRT19", "SOX9", "EPCAM", "HNF1B"]

PANCREATIC_ALL = sorted(set(
    PANCREATIC_PROGENITOR + ENDOCRINE + EXOCRINE + DUCTAL
))

ALL_MARKERS = sorted(set(ERYTHROID + PANCREATIC_ALL))

MODULES = {
    "erythroid": ERYTHROID,
    "pancreatic_all": PANCREATIC_ALL,
    "pancreatic_progenitor": PANCREATIC_PROGENITOR,
    "pancreatic_endocrine": ENDOCRINE,
    "pancreatic_exocrine": EXOCRINE,
    "pancreatic_ductal": DUCTAL,
}


# ============================================================
# COMMON FUNCTIONS
# ============================================================

def calculate_cell_metrics(expression, metadata, source, group_column):
    """
    expression: DataFrame indexed by cell ID, columns are gene symbols.
    metadata: DataFrame indexed by the same cell IDs.
    """

    expression = expression.reindex(
        index=metadata.index,
        columns=ALL_MARKERS,
        fill_value=0
    ).fillna(0)

    result = metadata.copy()

    for gene in ALL_MARKERS:
        result[f"count_{gene}"] = expression[gene].astype(np.int64)

    result["source"] = source

    total_umi = result["total_umi"].replace(0, np.nan)

    for module_name, genes in MODULES.items():

        counts = result[[f"count_{gene}" for gene in genes]]

        result[f"{module_name}_genes_detected"] = (
            counts.gt(0).sum(axis=1)
        )

        result[f"{module_name}_umi"] = counts.sum(axis=1)

        result[f"{module_name}_umi_per_10k"] = (
            result[f"{module_name}_umi"] / total_umi * 10000
        )

    result["erythroid_fraction"] = (
        result["erythroid_umi"] / total_umi
    )

    result["pancreatic_fraction"] = (
        result["pancreatic_all_umi"] / total_umi
    )

    return result


def summarise_cells(data, group_column):
    """Summarise marker detection and expression by cell population."""

    records = []

    for group_name, group in data.groupby(
        group_column, dropna=False, observed=True
    ):

        row = {
            group_column: group_name,
            "n_cells": len(group),
        }

        for module_name in MODULES:

            detected = group[f"{module_name}_genes_detected"]
            abundance = group[f"{module_name}_umi_per_10k"]

            row[f"median_{module_name}_genes_detected"] = (
                detected.median()
            )

            row[f"pct_{module_name}_at_least_1"] = (
                detected.ge(1).mean() * 100
            )

            row[f"pct_{module_name}_at_least_2"] = (
                detected.ge(2).mean() * 100
            )

            row[f"median_{module_name}_umi_per_10k"] = (
                abundance.median()
            )

            row[f"mean_{module_name}_umi_per_10k"] = (
                abundance.mean()
            )

        records.append(row)

    return pd.DataFrame(records)


# ============================================================
# 1. LOAD PRIMARY CELL GROUPS
# ============================================================

print("\n========== LOADING GSM5907968 CELL GROUPS ==========")

primary_meta = pd.read_csv(PRIMARY_GROUPS, sep="\t")

if primary_meta["barcode"].duplicated().any():
    raise ValueError("Duplicate GSM5907968 barcodes found.")

primary_meta = primary_meta.set_index("barcode", drop=False)

primary_meta["total_umi"] = pd.to_numeric(
    primary_meta["total_umi"], errors="raise"
)

print("Cells:", len(primary_meta))
print(primary_meta["analysis_group"].value_counts().to_string())


# ============================================================
# 2. EXTRACT EXPANDED MARKERS FROM PRIMARY MATRIX
# ============================================================

print("\n========== PROCESSING GSM5907968 EXPRESSION MATRIX ==========")

columns = [
    "barcode",
    "feature_id",
    "feature_name",
    "feature_type",
    "umi_count",
]

cell_barcodes = set(primary_meta.index)
marker_records = []

for chunk_number, chunk in enumerate(
    pd.read_csv(
        PRIMARY_MATRIX,
        header=None,
        names=columns,
        chunksize=500_000,
    ),
    start=1,
):

    selected = chunk[
        chunk["feature_type"].eq("Gene Expression")
        & chunk["barcode"].isin(cell_barcodes)
        & chunk["feature_name"].isin(ALL_MARKERS)
    ][["barcode", "feature_name", "umi_count"]]

    if not selected.empty:

        selected = (
            selected.groupby(
                ["barcode", "feature_name"],
                as_index=False,
                observed=True,
            )["umi_count"]
            .sum()
        )

        marker_records.append(selected)

    if chunk_number % 10 == 0:
        print(f"Processed {chunk_number} matrix chunks...")


if not marker_records:
    raise RuntimeError("No expanded marker expression records recovered.")


primary_expression_long = pd.concat(
    marker_records,
    ignore_index=True
)

# Aggregate duplicate barcode-gene records across chunks.
primary_expression_long = (
    primary_expression_long.groupby(
        ["barcode", "feature_name"],
        as_index=False,
        observed=True,
    )["umi_count"]
    .sum()
)

primary_expression = (
    primary_expression_long.pivot(
        index="barcode",
        columns="feature_name",
        values="umi_count"
    )
    .reindex(
        index=primary_meta.index,
        columns=ALL_MARKERS,
        fill_value=0
    )
    .fillna(0)
)

primary_expression.columns.name = None

print("Primary marker matrix:", primary_expression.shape)


# ============================================================
# 3. CALCULATE PRIMARY CELL-LEVEL METRICS
# ============================================================

print("\n========== CALCULATING PRIMARY CELL METRICS ==========")

primary_cells = calculate_cell_metrics(
    expression=primary_expression,
    metadata=primary_meta,
    source="GSE197064_GSM5907968",
    group_column="analysis_group",
)

primary_cells.to_csv(
    OUT / "GSM5907968_expanded_marker_cell_metrics.tsv.gz",
    sep="\t",
    compression="gzip",
)

primary_summary = summarise_cells(
    primary_cells,
    "analysis_group"
)

primary_summary.to_csv(
    OUT / "GSM5907968_expanded_marker_summary.tsv",
    sep="\t",
    index=False,
)

print(primary_summary.round(3).to_string(index=False))


# ============================================================
# 4. LOAD GSE230403 REFERENCE DATA
# ============================================================

print("\n========== LOADING GSE230403 REFERENCE ==========")

adata = ad.read_h5ad(
    REFERENCE_H5AD,
    backed="r"
)

if "gene_symbol" not in adata.var.columns:
    raise KeyError("gene_symbol column missing from reference AnnData.")

if "Celltype" not in adata.obs.columns:
    raise KeyError("Celltype annotation missing from reference AnnData.")

if "nCount_RNA" not in adata.obs.columns:
    raise KeyError("nCount_RNA missing from reference metadata.")

symbols = adata.var["gene_symbol"].astype(str).to_numpy()

selected_indices = np.where(
    np.isin(symbols, ALL_MARKERS)
)[0]

selected_symbols = symbols[selected_indices]

if len(selected_indices) == 0:
    raise RuntimeError("No marker genes found in reference AnnData.")

# Build a sparse mapping matrix to aggregate duplicate gene symbols.
unique_selected_symbols = [
    gene for gene in ALL_MARKERS if gene in set(selected_symbols)
]

symbol_to_column = {
    gene: i for i, gene in enumerate(unique_selected_symbols)
}

mapping_rows = np.arange(len(selected_indices))
mapping_columns = np.array([
    symbol_to_column[gene] for gene in selected_symbols
])

projection = csr_matrix(
    (
        np.ones(len(selected_indices), dtype=np.int8),
        (mapping_rows, mapping_columns),
    ),
    shape=(len(selected_indices), len(unique_selected_symbols)),
)

print("Reference cells:", adata.n_obs)
print("Reference features:", adata.n_vars)
print("Selected marker features:", len(selected_indices))
print("Unique selected symbols:", len(unique_selected_symbols))


# ============================================================
# 5. EXTRACT REFERENCE MARKER COUNTS IN CELL CHUNKS
# ============================================================

print("\n========== EXTRACTING REFERENCE MARKER EXPRESSION ==========")

reference_blocks = []
block_size = 2048

for start in range(0, adata.n_obs, block_size):

    end = min(start + block_size, adata.n_obs)

    X = adata.X[start:end, selected_indices]

    if not hasattr(X, "tocsr"):
        X = csr_matrix(X)
    else:
        X = X.tocsr()

    aggregated = X @ projection
    dense = aggregated.toarray()

    block = pd.DataFrame(
        dense,
        columns=unique_selected_symbols,
    )

    reference_blocks.append(block)

    if end % 10000 < block_size:
        print(f"Processed reference cells: {end}/{adata.n_obs}")

reference_expression = pd.concat(
    reference_blocks,
    ignore_index=True
)

reference_expression = reference_expression.reindex(
    columns=ALL_MARKERS,
    fill_value=0
)

reference_obs = adata.obs.copy()

reference_obs.index = reference_obs.index.astype(str)

reference_meta = pd.DataFrame(index=reference_obs.index)

reference_meta["cell_id"] = reference_obs.index
reference_meta["Celltype"] = (
    reference_obs["Celltype"]
    .astype("object")
    .fillna("Unannotated")
    .to_numpy()
)

reference_meta["geo_sample"] = (
    reference_obs["geo_sample"].astype(str).to_numpy()
)

reference_meta["ucsc_sample"] = (
    reference_obs["ucsc_sample"].astype(str).to_numpy()
)

reference_meta["PCW"] = reference_obs["PCW"].to_numpy()

reference_meta["total_umi"] = pd.to_numeric(
    reference_obs["nCount_RNA"],
    errors="coerce"
).to_numpy()

if len(reference_meta) != len(reference_expression):
    raise ValueError("Reference expression and metadata lengths differ.")

reference_expression.index = reference_meta.index

reference_cells = calculate_cell_metrics(
    expression=reference_expression,
    metadata=reference_meta,
    source="GSE230403",
    group_column="Celltype",
)

reference_cells["reference_group"] = np.where(
    reference_cells["Celltype"].eq("Erythroblast"),
    "Erythroblast",
    "Non-erythroblast"
)

reference_cells.to_csv(
    OUT / "GSE230403_expanded_marker_cell_metrics.tsv.gz",
    sep="\t",
    compression="gzip",
)

reference_summary = summarise_cells(
    reference_cells,
    "Celltype"
)

reference_summary.to_csv(
    OUT / "GSE230403_expanded_marker_summary_by_celltype.tsv",
    sep="\t",
    index=False,
)

reference_broad_summary = summarise_cells(
    reference_cells,
    "reference_group"
)

reference_broad_summary.to_csv(
    OUT / "GSE230403_expanded_marker_summary_broad.tsv",
    sep="\t",
    index=False,
)

print("\nREFERENCE BROAD SUMMARY")
print(reference_broad_summary.round(3).to_string(index=False))

adata.file.close()


# ============================================================
# 6. COMBINE COMPARISON SUMMARIES
# ============================================================

primary_comparison = primary_summary.copy()
primary_comparison = primary_comparison.rename(
    columns={"analysis_group": "population"}
)
primary_comparison.insert(
    0, "dataset", "GSE197064_GSM5907968"
)

reference_comparison = reference_summary.copy()
reference_comparison = reference_comparison.rename(
    columns={"Celltype": "population"}
)
reference_comparison.insert(
    0, "dataset", "GSE230403"
)

combined_summary = pd.concat(
    [primary_comparison, reference_comparison],
    ignore_index=True,
    sort=False,
)

combined_summary.to_csv(
    OUT / "expanded_marker_comparison_all_populations.tsv",
    sep="\t",
    index=False,
)


# ============================================================
# 7. FIGURE 1: CELL-LEVEL ERYTHROID VS PANCREATIC SIGNAL
# ============================================================

print("\n========== GENERATING FIGURES ==========")

fig, axes = plt.subplots(
    1, 2,
    figsize=(14, 6),
    constrained_layout=True
)

group_order = [
    "A_low_gene_Hb_dominant",
    "B_high_gene_Hb_dominant",
    "C_low_Hb",
    "D_intermediate_Hb",
]

for group in group_order:

    subset = primary_cells[
        primary_cells["analysis_group"].eq(group)
    ]

    axes[0].scatter(
        np.log1p(subset["erythroid_umi_per_10k"]),
        np.log1p(subset["pancreatic_all_umi_per_10k"]),
        s=10,
        alpha=0.35,
        label=group,
    )

axes[0].set_xlabel("log1p erythroid marker UMIs per 10,000")
axes[0].set_ylabel("log1p pancreatic marker UMIs per 10,000")
axes[0].set_title("GSE197064 GSM5907968")
axes[0].legend(fontsize=7, frameon=False)

reference_plot = reference_cells[
    reference_cells["Celltype"].isin([
        "Erythroblast",
        "Pancreatic Progenitor",
        "Alpha",
        "Beta",
        "Delta",
        "Acinar Immature",
        "Ductal Immature",
    ])
]

for celltype, subset in reference_plot.groupby("Celltype"):

    axes[1].scatter(
        np.log1p(subset["erythroid_umi_per_10k"]),
        np.log1p(subset["pancreatic_all_umi_per_10k"]),
        s=9,
        alpha=0.3,
        label=celltype,
    )

axes[1].set_xlabel("log1p erythroid marker UMIs per 10,000")
axes[1].set_ylabel("log1p pancreatic marker UMIs per 10,000")
axes[1].set_title("GSE230403 reference populations")
axes[1].legend(fontsize=7, frameon=False)

fig.savefig(
    FIG / "erythroid_vs_pancreatic_marker_expression.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close(fig)


# ============================================================
# 8. FIGURE 2: MODULE DETECTION HEATMAP
# ============================================================

heatmap_rows = []

for group in group_order:

    subset = primary_cells[
        primary_cells["analysis_group"].eq(group)
    ]

    row = {"population": group}

    for module in MODULES:

        row[module] = (
            subset[f"{module}_genes_detected"].ge(1).mean() * 100
        )

    heatmap_rows.append(row)


selected_reference_types = [
    "Erythroblast",
    "Pancreatic Progenitor",
    "Alpha",
    "Beta",
    "Delta",
    "Acinar Immature",
    "Acinar Secretory",
    "Ductal Immature",
    "Ductal Maturing",
]

for celltype in selected_reference_types:

    subset = reference_cells[
        reference_cells["Celltype"].eq(celltype)
    ]

    if subset.empty:
        continue

    row = {"population": f"Reference: {celltype}"}

    for module in MODULES:

        row[module] = (
            subset[f"{module}_genes_detected"].ge(1).mean() * 100
        )

    heatmap_rows.append(row)


heatmap_data = pd.DataFrame(heatmap_rows).set_index("population")

module_labels = [
    "erythroid",
    "pancreatic_all",
    "pancreatic_progenitor",
    "pancreatic_endocrine",
    "pancreatic_exocrine",
    "pancreatic_ductal",
]

values = heatmap_data[module_labels].to_numpy(dtype=float)

fig_height = max(6, len(heatmap_data) * 0.38)

fig, ax = plt.subplots(
    figsize=(11, fig_height),
    constrained_layout=True
)

im = ax.imshow(
    values,
    aspect="auto",
    interpolation="nearest",
    vmin=0,
    vmax=100,
)

ax.set_xticks(np.arange(len(module_labels)))
ax.set_xticklabels(
    module_labels,
    rotation=35,
    ha="right",
)

ax.set_yticks(np.arange(len(heatmap_data)))
ax.set_yticklabels(heatmap_data.index)

ax.set_title("Percentage of cells expressing at least one marker per module")

cbar = fig.colorbar(im, ax=ax)
cbar.set_label("Cells positive (%)")

fig.savefig(
    FIG / "marker_module_detection_heatmap.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close(fig)

heatmap_data.to_csv(
    OUT / "marker_module_detection_percentages.tsv",
    sep="\t",
)


# ============================================================
# 9. MARKER AVAILABILITY AND OUTPUT CHECKS
# ============================================================

availability = pd.DataFrame({
    "gene": ALL_MARKERS,
    "module": [
        ";".join(
            name for name, genes in MODULES.items()
            if gene in genes
        )
        for gene in ALL_MARKERS
    ],
    "primary_detected_cells": [
        int(primary_expression[gene].gt(0).sum())
        for gene in ALL_MARKERS
    ],
    "reference_detected_cells": [
        int(reference_expression[gene].gt(0).sum())
        for gene in ALL_MARKERS
    ],
})

availability.to_csv(
    OUT / "expanded_marker_availability.tsv",
    sep="\t",
    index=False,
)


# ============================================================
# 10. MARKDOWN REPORT
# ============================================================

report = f"""# Expanded erythroid and pancreatic identity analysis

## Objective

This analysis investigates whether haemoglobin-dominant cells in
GSM5907968 show a coordinated erythroid marker programme, a pancreatic
marker programme, or evidence of both.

The analysis compares GSM5907968 with the annotated GSE230403 human
fetal pancreas reference dataset.

## Marker programmes

- Erythroid: {len(ERYTHROID)} genes.
- Pancreatic progenitor/epithelial: {len(PANCREATIC_PROGENITOR)} genes.
- Endocrine hormones: {len(ENDOCRINE)} genes.
- Exocrine: {len(EXOCRINE)} genes.
- Ductal: {len(DUCTAL)} genes.

The pancreatic modules overlap where biologically appropriate. EPCAM
and HNF1B, for example, are included in more than one module.

## GSM5907968 cell groups

{primary_summary.round(3).to_markdown(index=False)}

## GSE230403 reference populations

Broad reference comparison:

{reference_broad_summary.round(3).to_markdown(index=False)}

## Interpretation guidance

A coordinated erythroid programme is supported by expression of multiple
erythroid-associated genes in the same cells, rather than haemoglobin
expression alone.

Pancreatic marker detection may support retention of pancreatic identity,
but individual markers are not definitive cell-type labels. Progenitor,
endocrine, exocrine and ductal programmes must be interpreted separately.

The GSE230403 reference is snRNA-seq, whereas GSE197064 is scRNA-seq.
Differences in RNA capture, cell/nucleus preparation, sequencing and
normalisation can affect expression magnitude and marker detection.

The reference dataset is useful for comparing broad expression patterns,
but its values should not be treated as directly interchangeable with
those from GSM5907968.

Marker expression alone cannot distinguish conclusively between true
erythroid cells, ambient RNA, doublets, damaged cells or other technical
effects. The analysis is descriptive and does not make a filtering
decision.

## Figures

- `figures/erythroid_identity/erythroid_vs_pancreatic_marker_expression.png`
- `figures/erythroid_identity/marker_module_detection_heatmap.png`

## Output tables

- `results/erythroid_identity/GSM5907968_expanded_marker_cell_metrics.tsv.gz`
- `results/erythroid_identity/GSM5907968_expanded_marker_summary.tsv`
- `results/erythroid_identity/GSE230403_expanded_marker_cell_metrics.tsv.gz`
- `results/erythroid_identity/GSE230403_expanded_marker_summary_by_celltype.tsv`
- `results/erythroid_identity/GSE230403_expanded_marker_summary_broad.tsv`
- `results/erythroid_identity/expanded_marker_comparison_all_populations.tsv`
- `results/erythroid_identity/marker_module_detection_percentages.tsv`
- `results/erythroid_identity/expanded_marker_availability.tsv`
"""

report_path = DOCS / "10_erythroid_and_pancreatic_identity.md"
report_path.write_text(report)

print("\n========== ANALYSIS COMPLETE ==========")
print("Cell-level outputs:", OUT)
print("Figures:", FIG)
print("Report:", report_path)
print("\nPrimary cell counts:", len(primary_cells))
print("Reference cell counts:", len(reference_cells))
print("Expanded markers:", len(ALL_MARKERS))
