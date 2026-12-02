#!/usr/bin/env python3
"""Investigate unusually low detected-gene counts in GSM5907968."""

from pathlib import Path
import pandas as pd

qc_file = Path("results/quality_control/cell_qc_metrics.tsv")
matrix_file = Path(
    "data/processed/GSE197064/"
    "GSM5907968_151820_final_matrix.csv.gz"
)
out_dir = Path("results/quality_control")
out_dir.mkdir(parents=True, exist_ok=True)

qc = pd.read_csv(qc_file, sep="\t")

library_qc = qc[qc["library"] == "GSM5907968"].copy()
low_cells = set(
    library_qc.loc[
        library_qc["detected_genes"] < 200, "barcode"
    ]
)

print(f"Low-gene cells: {len(low_cells):,}")

columns = [
    "barcode", "feature_id", "feature_name",
    "feature_type", "umi_count"
]

records = []

for chunk in pd.read_csv(
    matrix_file,
    header=None,
    names=columns,
    chunksize=500_000,
):
    genes = chunk[
        chunk["feature_type"].eq("Gene Expression")
        & chunk["barcode"].isin(low_cells)
    ]

    if genes.empty:
        continue

    grouped = genes.groupby("barcode").agg(
        total_umi=("umi_count", "sum"),
        detected_genes=("umi_count", lambda x: (x > 0).sum()),
        highest_single_gene_umi=("umi_count", "max"),
    )

    records.append(grouped)

diagnostic = pd.concat(records).groupby(level=0).sum()
diagnostic["highest_single_gene_umi"] = (
    pd.concat(records)["highest_single_gene_umi"]
    .groupby(level=0).max()
)

diagnostic["dominant_gene_fraction_pct"] = (
    diagnostic["highest_single_gene_umi"]
    / diagnostic["total_umi"] * 100
)

diagnostic = diagnostic.reset_index().rename(
    columns={"barcode": "barcode"}
)

diagnostic = diagnostic.merge(
    library_qc[
        ["barcode", "mitochondrial_pct", "mitochondrial_umi",
         "assignment_status", "developmental_stage"]
    ],
    on="barcode",
    how="left",
)

diagnostic.to_csv(
    out_dir / "GSM5907968_low_gene_cell_diagnostic.tsv",
    sep="\t",
    index=False,
)

print("\nLOW-GENE CELL DIAGNOSTICS")
print(
    diagnostic[
        [
            "total_umi",
            "detected_genes",
            "highest_single_gene_umi",
            "dominant_gene_fraction_pct",
            "mitochondrial_pct",
        ]
    ].describe(percentiles=[0.1, 0.25, 0.5, 0.75, 0.9]).round(2)
)

print("\nTop 15 cells by dominant-gene fraction:")
print(
    diagnostic.sort_values(
        "dominant_gene_fraction_pct", ascending=False
    ).head(15).to_string(index=False)
)

print("\nSaved diagnostic table:")
print(out_dir / "GSM5907968_low_gene_cell_diagnostic.tsv")
