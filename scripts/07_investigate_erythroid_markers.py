#!/usr/bin/env python3
"""
Investigate haemoglobin and erythroid-associated markers across GSE197064.

All expression barcodes are retained, including cells with zero counts
for the selected markers. No cell identities are assigned and no cells
are filtered.
"""

from pathlib import Path
import pandas as pd

DATA_DIR = Path("data/processed/GSE197064")
QC_FILE = Path("results/quality_control/cell_qc_metrics.tsv")
OUT_DIR = Path("results/quality_control")
OUT_DIR.mkdir(parents=True, exist_ok=True)

haemoglobin = [
    "HBG2", "HBG1", "HBA1", "HBA2", "HBB", "HBD", "HBE1"
]

erythroid = [
    "GYPA", "GYPB", "ALAS2", "SLC4A1", "AHSP",
    "KLF1", "TFRC", "EPOR", "BPGM", "CA1"
]

markers = haemoglobin + erythroid

columns = [
    "barcode", "feature_id", "feature_name",
    "feature_type", "umi_count",
]

qc = pd.read_csv(QC_FILE, sep="\t")

all_marker_counts = []
available_by_library = {}

for matrix_file in sorted(DATA_DIR.glob("*_final_matrix.csv.gz")):
    library = matrix_file.name.split("_")[0]
    print(f"\nScanning {library}...")

    parts = []

    for chunk in pd.read_csv(
        matrix_file,
        header=None,
        names=columns,
        chunksize=500_000,
    ):
        selected = chunk[
            chunk["feature_type"].eq("Gene Expression")
            & chunk["feature_name"].isin(markers)
        ][["barcode", "feature_name", "umi_count"]]

        if not selected.empty:
            parts.append(selected)

    if parts:
        counts = pd.concat(parts, ignore_index=True)
        counts = counts.groupby(
            ["barcode", "feature_name"]
        )["umi_count"].sum().unstack(fill_value=0)
    else:
        counts = pd.DataFrame()

    available_by_library[library] = (
        sorted(counts.columns.tolist()) if not counts.empty else []
    )

    if not counts.empty:
        counts = counts.reindex(columns=markers, fill_value=0)
        counts["library"] = library
        counts.index.name = "barcode"
        all_marker_counts.append(counts.reset_index())

    print(f"  Available markers: {available_by_library[library]}")

# Combine observed marker counts.
if all_marker_counts:
    marker_counts = pd.concat(all_marker_counts, ignore_index=True)
else:
    marker_counts = pd.DataFrame(columns=["library", "barcode"] + markers)

# Start from ALL QC cells, then add marker counts.
profiles = qc[
    [
        "library", "barcode", "detected_genes",
        "total_umi", "developmental_stage",
        "assignment_status",
    ]
].merge(
    marker_counts,
    on=["library", "barcode"],
    how="left",
    validate="one_to_one",
)

profiles[markers] = profiles[markers].fillna(0)

profiles["haemoglobin_umi"] = profiles[haemoglobin].sum(axis=1)
profiles["other_erythroid_umi"] = profiles[erythroid].sum(axis=1)

profiles["haemoglobin_positive"] = profiles["haemoglobin_umi"] > 0
profiles["other_erythroid_positive"] = profiles["other_erythroid_umi"] > 0

profiles["any_selected_marker_positive"] = (
    profiles[markers].sum(axis=1) > 0
)

profiles["both_marker_groups_positive"] = (
    profiles["haemoglobin_positive"]
    & profiles["other_erythroid_positive"]
)

profiles.to_csv(
    OUT_DIR / "erythroid_marker_cell_profiles.tsv",
    sep="\t",
    index=False,
)

# Every percentage now uses ALL expression cells in each library.
summary = []

for library, group in profiles.groupby("library"):
    row = {
        "library": library,
        "all_expression_cells": len(group),
        "haemoglobin_positive_cells": int(
            group["haemoglobin_positive"].sum()
        ),
        "other_erythroid_positive_cells": int(
            group["other_erythroid_positive"].sum()
        ),
        "both_groups_positive_cells": int(
            group["both_marker_groups_positive"].sum()
        ),
        "any_marker_positive_cells": int(
            group["any_selected_marker_positive"].sum()
        ),
    }

    for label, column in [
        ("haemoglobin", "haemoglobin_positive"),
        ("other_erythroid", "other_erythroid_positive"),
        ("both_groups", "both_marker_groups_positive"),
        ("any_marker", "any_selected_marker_positive"),
    ]:
        row[f"{label}_percent_all_cells"] = (
            group[column].mean() * 100
        )

    for marker in markers:
        row[f"{marker}_positive_cells"] = int(
            (group[marker] > 0).sum()
        )

    summary.append(row)

summary = pd.DataFrame(summary)

summary.to_csv(
    OUT_DIR / "erythroid_marker_summary_by_library.tsv",
    sep="\t",
    index=False,
)

# Focus on all low-gene cells, including those with no selected markers.
low = profiles[
    (profiles["library"] == "GSM5907968")
    & (profiles["detected_genes"] < 200)
].copy()

print("\nERYTHROID MARKER SUMMARY BY LIBRARY")
print(summary.round(2).to_string(index=False))

print("\nGSM5907968 LOW-GENE CELLS")
print(f"All low-gene cells: {len(low):,}")
print(
    "Haemoglobin-positive:",
    int(low["haemoglobin_positive"].sum())
)
print(
    "Other erythroid-marker-positive:",
    int(low["other_erythroid_positive"].sum())
)
print(
    "Both groups positive:",
    int(low["both_marker_groups_positive"].sum())
)
print(
    "No selected markers detected:",
    int((~low["any_selected_marker_positive"]).sum())
)

print("\nLOW-GENE CELL MARKER COUNTS")
for marker in markers:
    n = int((low[marker] > 0).sum())
    if n:
        print(f"{marker}: {n:,}")

print("\nSaved corrected all-cell marker profiles and summary.")
