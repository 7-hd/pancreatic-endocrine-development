#!/usr/bin/env python3
"""
Identify the most abundant genes in GSM5907968 cells
with fewer than 200 detected genes.
"""

from pathlib import Path
import pandas as pd

matrix = Path(
    "data/processed/GSE197064/"
    "GSM5907968_151820_final_matrix.csv.gz"
)
qc_file = Path("results/quality_control/cell_qc_metrics.tsv")
out_dir = Path("results/quality_control")

qc = pd.read_csv(qc_file, sep="\t")

low_cells = set(
    qc.loc[
        (qc["library"] == "GSM5907968")
        & (qc["detected_genes"] < 200),
        "barcode"
    ]
)

columns = [
    "barcode", "feature_id", "feature_name",
    "feature_type", "umi_count"
]

parts = []

for chunk in pd.read_csv(
    matrix,
    header=None,
    names=columns,
    chunksize=500_000,
):
    selected = chunk[
        chunk["barcode"].isin(low_cells)
        & chunk["feature_type"].eq("Gene Expression")
    ][["barcode", "feature_name", "umi_count"]]

    if not selected.empty:
        parts.append(selected)

counts = pd.concat(parts, ignore_index=True)

# Aggregate repeated barcode-gene combinations, if any.
counts = (
    counts.groupby(["barcode", "feature_name"], as_index=False)
    ["umi_count"].sum()
)

counts = counts.sort_values(
    ["barcode", "umi_count"],
    ascending=[True, False]
)

counts["gene_rank"] = counts.groupby("barcode").cumcount() + 1

top_genes = counts[counts["gene_rank"] <= 3].copy()

top_genes.to_csv(
    out_dir / "GSM5907968_low_gene_top3_genes.tsv",
    sep="\t",
    index=False,
)

# Summarise the most frequent dominant genes.
dominant = top_genes[top_genes["gene_rank"] == 1]

frequency = (
    dominant["feature_name"]
    .value_counts()
    .rename_axis("gene")
    .reset_index(name="number_of_cells")
)

frequency["percentage_of_low_gene_cells"] = (
    frequency["number_of_cells"] / len(low_cells) * 100
)

frequency.to_csv(
    out_dir / "GSM5907968_dominant_gene_frequency.tsv",
    sep="\t",
    index=False,
)

print("MOST FREQUENT DOMINANT GENES")
print(frequency.head(20).round(2).to_string(index=False))

print("\nEXAMPLES: TOP THREE GENES IN TEN CELLS")
print(
    top_genes.groupby("barcode")
    .head(3)
    .groupby("barcode")
    .head(3)
    .head(30)
    .to_string(index=False)
)

print("\nSaved:")
print(out_dir / "GSM5907968_low_gene_top3_genes.tsv")
print(out_dir / "GSM5907968_dominant_gene_frequency.tsv")
