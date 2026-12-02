"""
Script: 02_build_cell_metadata.py

Purpose:
    Build one unified metadata table for all cells in GSE197064.

Inputs:
    - Four expression matrices (barcode column only)
    - Four corresponding demultiplexing metadata files

Outputs:
    - results/dataset_audit/cell_metadata.tsv
    - results/dataset_audit/cell_metadata_summary.tsv

Important:
    All expression barcodes are retained, including those without
    metadata assignments. Metadata eligibility is not equivalent
    to final quality-control eligibility.
"""

from pathlib import Path
import re
import pandas as pd

BASE = Path("data/processed/GSE197064")
OUT = Path("results/dataset_audit")
OUT.mkdir(parents=True, exist_ok=True)

LIBRARIES = {
    "GSM5907965": ("121313", "demultiplexing_121313PCW"),
    "GSM5907966": ("121419", "demultiplexing_121419PCW"),
    "GSM5907967": ("131419", "demultiplexing_131419PCW"),
    "GSM5907968": ("151820", "demultiplexing_151820PCW"),
}


def normalise_assignment(value):
    """Classify metadata labels and extract developmental stage."""
    if pd.isna(value):
        return "no_metadata", None

    value = str(value).strip()

    match = re.fullmatch(r"(\d+)PCW(?:_\d+)?", value, flags=re.I)
    if match:
        return "stage_assigned", f"{match.group(1)}PCW"

    if value.lower() == "unassigned":
        return "unassigned", None

    if value.lower() == "doublet":
        return "doublet", None

    return "other", None


all_cells = []

for gsm, (matrix_suffix, demux_suffix) in LIBRARIES.items():
    print(f"Processing {gsm}...", flush=True)

    matrix = BASE / f"{gsm}_{matrix_suffix}_final_matrix.csv.gz"
    demux = BASE / f"{gsm}_{demux_suffix}.csv.gz"

    if not matrix.exists() or not demux.exists():
        raise FileNotFoundError(f"Missing input file for {gsm}")

    # Extract unique cell barcodes from the expression matrix.
    barcodes = set()

    for chunk in pd.read_csv(
        matrix,
        header=None,
        usecols=[0],
        names=["barcode"],
        chunksize=500_000,
        dtype=str
    ):
        barcodes.update(chunk["barcode"].dropna().unique())

    cells = pd.DataFrame({"barcode": sorted(barcodes)})

    # Read the corresponding cell-demultiplexing information.
    metadata = pd.read_csv(demux, dtype=str)
    metadata.columns = metadata.columns.str.strip()

    columns = {c.lower(): c for c in metadata.columns}
    barcode_col = columns.get("barcode")

    if barcode_col is None:
        raise ValueError(f"Barcode column missing in {demux}")

    assignment_cols = [c for c in metadata.columns if c != barcode_col]

    if len(assignment_cols) != 1:
        raise ValueError(f"Unexpected metadata columns in {demux}")

    assignment_col = assignment_cols[0]

    metadata = metadata[[barcode_col, assignment_col]].copy()
    metadata.columns = ["barcode", "original_assignment"]

    # Check for conflicting assignments before removing duplicate rows.
    conflicts = (
        metadata.groupby("barcode")["original_assignment"]
        .nunique(dropna=False)
        .gt(1)
    )

    if conflicts.any():
        raise ValueError(
            f"{gsm}: conflicting assignments for "
            f"{int(conflicts.sum())} barcodes"
        )

    metadata = metadata.drop_duplicates(subset="barcode")

    # Left join retains every expression barcode.
    cells = cells.merge(metadata, on="barcode", how="left")

    classifications = cells["original_assignment"].apply(
        normalise_assignment
    )

    cells["assignment_status"] = classifications.map(lambda x: x[0])
    cells["developmental_stage"] = classifications.map(lambda x: x[1])

    cells.insert(0, "library", gsm)
    cells.insert(
        0, "cell_id",
        gsm + "_" + cells["barcode"].astype(str)
    )

    cells["metadata_match"] = cells["original_assignment"].notna()

    # This indicates metadata suitability only, not final QC approval.
    cells["eligible_for_stage_analysis"] = (
        cells["assignment_status"] == "stage_assigned"
    )

    all_cells.append(cells)

    print(
        f"  Expression cells: {len(cells):,} | "
        f"Stage assigned: {cells['eligible_for_stage_analysis'].sum():,}"
    )

# Combine all four libraries.
combined = pd.concat(all_cells, ignore_index=True)

if combined["cell_id"].duplicated().any():
    raise ValueError("Duplicate cell IDs detected across libraries.")

# Summarise metadata status by library.
summary = (
    combined.groupby(["library", "assignment_status"])
    .size()
    .unstack(fill_value=0)
    .reset_index()
)

combined.to_csv(OUT / "cell_metadata.tsv", sep="\t", index=False)
summary.to_csv(
    OUT / "cell_metadata_summary.tsv",
    sep="\t",
    index=False
)

print("\nCELL METADATA TABLE CREATED")
print(f"Total expression cells: {len(combined):,}")
print(
    "Stage-assigned cells: "
    f"{combined['eligible_for_stage_analysis'].sum():,}"
)
print("\nMetadata status by library:")
print(summary.to_string(index=False))
print(f"\nSaved to: {OUT}")
