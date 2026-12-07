#!/usr/bin/env python3
"""
Characterise transcriptome-wide expression in GSM5907968 cells
stratified by haemoglobin expression dominance and detected-gene count.
"""

from pathlib import Path
import pandas as pd

# ---------------------------------------------------------
# Paths
# ---------------------------------------------------------

matrix_file = Path(
    "data/processed/GSE197064/"
    "GSM5907968_151820_final_matrix.csv.gz"
)

profile_file = Path(
    "results/quality_control/"
    "erythroid_marker_cell_profiles.tsv"
)

qc_file = Path(
    "results/quality_control/cell_qc_metrics.tsv"
)

out_dir = Path("results/quality_control")
out_dir.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------
# Marker definitions
# ---------------------------------------------------------

haemoglobin_genes = {
    "HBG2", "HBG1", "HBA1", "HBA2",
    "HBB", "HBD", "HBE1"
}

other_erythroid_genes = {
    "GYPA", "GYPB", "ALAS2", "SLC4A1",
    "AHSP", "KLF1", "TFRC", "EPOR",
    "BPGM", "CA1"
}

# ---------------------------------------------------------
# Load existing cell-level measurements
# ---------------------------------------------------------

profiles = pd.read_csv(profile_file, sep="\t")
qc = pd.read_csv(qc_file, sep="\t")

profiles = profiles[
    profiles["library"].eq("GSM5907968")
].copy()

qc = qc[
    qc["library"].eq("GSM5907968")
].copy()

# The marker profile already contains total_umi and detected_genes.
# Merge only mitochondrial percentage to avoid duplicate columns.
cells = profiles.merge(
    qc[["barcode", "mitochondrial_pct"]],
    on="barcode",
    how="inner",
    validate="one_to_one",
)

cells["haemoglobin_fraction"] = (
    cells["haemoglobin_umi"] / cells["total_umi"]
)

if cells["total_umi"].isna().any() or (cells["total_umi"] <= 0).any():
    raise ValueError("Invalid total UMI values detected.")

# ---------------------------------------------------------
# Define comparison groups
# ---------------------------------------------------------

conditions = [
    (
        cells["haemoglobin_fraction"].ge(0.50)
        & cells["detected_genes"].lt(200)
    ),
    (
        cells["haemoglobin_fraction"].ge(0.50)
        & cells["detected_genes"].ge(200)
    ),
    cells["haemoglobin_fraction"].lt(0.10),
    (
        cells["haemoglobin_fraction"].ge(0.10)
        & cells["haemoglobin_fraction"].lt(0.50)
    ),
]

group_names = [
    "A_low_gene_Hb_dominant",
    "B_high_gene_Hb_dominant",
    "C_low_Hb",
    "D_intermediate_Hb",
]

cells["analysis_group"] = pd.Series(
    pd.NA, index=cells.index, dtype="object"
)

for condition, group_name in zip(conditions, group_names):
    cells.loc[condition, "analysis_group"] = group_name

if cells["analysis_group"].isna().any():
    raise ValueError("Some cells were not assigned to an analysis group.")

# Save cell-level group assignments
cells.to_csv(
    out_dir / "GSM5907968_transcriptome_group_assignments.tsv",
    sep="\t",
    index=False,
)

# ---------------------------------------------------------
# Summarise groups
# ---------------------------------------------------------

group_summary = (
    cells.groupby("analysis_group", observed=True)
    .agg(
        n_cells=("barcode", "nunique"),
        median_total_umi=("total_umi", "median"),
        median_detected_genes=("detected_genes", "median"),
        median_haemoglobin_umi=("haemoglobin_umi", "median"),
        median_other_erythroid_umi=("other_erythroid_umi", "median"),
        median_haemoglobin_fraction=("haemoglobin_fraction", "median"),
        median_mitochondrial_pct=("mitochondrial_pct", "median"),
        pct_stage_assigned=(
            "assignment_status",
            lambda x: x.eq("stage_assigned").mean() * 100,
        ),
    )
    .reset_index()
)

group_summary.to_csv(
    out_dir / "GSM5907968_transcriptome_group_summary.tsv",
    sep="\t",
    index=False,
)

print("\nCELL GROUP SUMMARY")
print(group_summary.round(3).to_string(index=False))

# ---------------------------------------------------------
# Map barcodes to groups
# ---------------------------------------------------------

barcode_to_group = dict(
    zip(cells["barcode"], cells["analysis_group"])
)

group_total_umi = (
    cells.groupby("analysis_group", observed=True)["total_umi"]
    .sum()
    .to_dict()
)

group_cell_counts = (
    cells.groupby("analysis_group", observed=True)["barcode"]
    .nunique()
    .to_dict()
)

# ---------------------------------------------------------
# Process expression matrix in chunks
#
# First aggregate by barcode + gene within each chunk.
# Then combine chunks and aggregate again by barcode + gene.
# This prevents a cell from being counted more than once
# for the same gene when calculating detection frequency.
# ---------------------------------------------------------

columns = [
    "barcode",
    "feature_id",
    "feature_name",
    "feature_type",
    "umi_count",
]

cell_gene_records = []

print("\nProcessing original expression matrix...")

for chunk_number, chunk in enumerate(
    pd.read_csv(
        matrix_file,
        header=None,
        names=columns,
        chunksize=500_000,
    ),
    start=1,
):
    selected = chunk[
        chunk["feature_type"].eq("Gene Expression")
        & chunk["barcode"].isin(barcode_to_group)
    ][["barcode", "feature_name", "umi_count"]]

    if selected.empty:
        continue

    selected = (
        selected.groupby(
            ["barcode", "feature_name"],
            as_index=False,
            observed=True,
        )["umi_count"]
        .sum()
    )

    cell_gene_records.append(selected)

    if chunk_number % 10 == 0:
        print(f"Processed {chunk_number} chunks...")

if not cell_gene_records:
    raise RuntimeError("No expression records were recovered.")

print("\nCombining cell-gene expression records...")

cell_gene = pd.concat(
    cell_gene_records,
    ignore_index=True,
)

# A barcode-gene pair may occur in more than one input chunk.
cell_gene = (
    cell_gene.groupby(
        ["barcode", "feature_name"],
        as_index=False,
        observed=True,
    )["umi_count"]
    .sum()
)

cell_gene["analysis_group"] = (
    cell_gene["barcode"].map(barcode_to_group)
)

# ---------------------------------------------------------
# Summarise gene expression by group
# ---------------------------------------------------------

gene_expression = (
    cell_gene.groupby(
        ["analysis_group", "feature_name"],
        as_index=False,
        observed=True,
    )
    .agg(
        total_gene_umi=("umi_count", "sum"),
        cells_expressing=("barcode", "nunique"),
    )
)

gene_expression["group_cell_count"] = (
    gene_expression["analysis_group"].map(group_cell_counts)
)

gene_expression["group_total_umi"] = (
    gene_expression["analysis_group"].map(group_total_umi)
)

gene_expression["pct_cells_expressing"] = (
    gene_expression["cells_expressing"]
    / gene_expression["group_cell_count"] * 100
)

gene_expression["pooled_umi_per_10k"] = (
    gene_expression["total_gene_umi"]
    / gene_expression["group_total_umi"] * 10000
)

gene_expression.to_csv(
    out_dir / "GSM5907968_transcriptome_gene_expression_by_group.tsv",
    sep="\t",
    index=False,
)

# ---------------------------------------------------------
# Rank genes excluding haemoglobin and other erythroid markers
# ---------------------------------------------------------

non_haemoglobin = gene_expression[
    ~gene_expression["feature_name"].isin(haemoglobin_genes)
].copy()

non_erythroid_marker = non_haemoglobin[
    ~non_haemoglobin["feature_name"].isin(other_erythroid_genes)
].copy()

for group_name in group_names:
    subset = non_erythroid_marker[
        non_erythroid_marker["analysis_group"].eq(group_name)
    ].copy()

    subset = subset.sort_values(
        ["pct_cells_expressing", "pooled_umi_per_10k"],
        ascending=False,
    )

    subset.head(50).to_csv(
        out_dir / (
            f"GSM5907968_top50_nonerythroid_genes_"
            f"{group_name}.tsv"
        ),
        sep="\t",
        index=False,
    )

# Also rank genes excluding haemoglobin genes only.
for group_name in group_names:
    subset = non_haemoglobin[
        non_haemoglobin["analysis_group"].eq(group_name)
    ].copy()

    subset = subset.sort_values(
        ["pooled_umi_per_10k", "pct_cells_expressing"],
        ascending=False,
    )

    subset.head(50).to_csv(
        out_dir / (
            f"GSM5907968_top50_nonhaemoglobin_genes_"
            f"{group_name}.tsv"
        ),
        sep="\t",
        index=False,
    )

# ---------------------------------------------------------
# Save erythroid marker expression comparison
# ---------------------------------------------------------

all_erythroid_markers = (
    haemoglobin_genes | other_erythroid_genes
)

marker_comparison = gene_expression[
    gene_expression["feature_name"].isin(all_erythroid_markers)
].copy()

marker_comparison.to_csv(
    out_dir / "GSM5907968_erythroid_marker_expression_by_group.tsv",
    sep="\t",
    index=False,
)

# ---------------------------------------------------------
# Print top non-erythroid genes
# ---------------------------------------------------------

print("\nTOP 20 NON-ERYTHROID GENES PER GROUP")

for group_name in group_names:
    subset = non_erythroid_marker[
        non_erythroid_marker["analysis_group"].eq(group_name)
    ].sort_values(
        ["pct_cells_expressing", "pooled_umi_per_10k"],
        ascending=False,
    )

    print(f"\n--- {group_name} ---")
    print(
        subset.head(20)[
            [
                "feature_name",
                "cells_expressing",
                "pct_cells_expressing",
                "total_gene_umi",
                "pooled_umi_per_10k",
            ]
        ].round(3).to_string(index=False)
    )

print("\nANALYSIS COMPLETE")
print(f"Output directory: {out_dir}")
