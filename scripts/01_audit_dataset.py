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

EXPRESSION_COLUMNS = [
    "barcode", "feature_id", "feature_name", "feature_type", "umi_count"
]

summary = []
assignment_tables = []

for gsm, (matrix_suffix, demux_suffix) in LIBRARIES.items():
    print(f"\nAuditing {gsm}...", flush=True)

    matrix = BASE / f"{gsm}_{matrix_suffix}_final_matrix.csv.gz"
    demux = BASE / f"{gsm}_{demux_suffix}.csv.gz"

    if not matrix.exists() or not demux.exists():
        raise FileNotFoundError(f"Missing input for {gsm}: {matrix} or {demux}")

    # Read expression matrix in chunks to limit memory use.
    expression_barcodes = set()
    features = set()
    feature_type_rows = {}
    expression_rows = 0
    total_umi = 0

    for chunk in pd.read_csv(
        matrix,
        header=None,
        names=EXPRESSION_COLUMNS,
        chunksize=500_000
    ):
        expression_rows += len(chunk)
        expression_barcodes.update(chunk["barcode"].dropna().astype(str).unique())
        features.update(chunk["feature_id"].dropna().astype(str).unique())
        total_umi += pd.to_numeric(
            chunk["umi_count"], errors="coerce"
        ).fillna(0).sum()

        counts = chunk["feature_type"].value_counts()
        for feature_type, count in counts.items():
            feature_type_rows[feature_type] = (
                feature_type_rows.get(feature_type, 0) + int(count)
            )

    # Read metadata and identify barcode/assignment columns.
    metadata = pd.read_csv(demux, dtype=str)
    metadata.columns = metadata.columns.str.strip()

    column_lookup = {c.lower(): c for c in metadata.columns}

    barcode_column = column_lookup.get("barcode")
    if barcode_column is None:
        raise ValueError(f"No barcode column found in {demux}")

    assignment_columns = [
        c for c in metadata.columns if c != barcode_column
    ]
    if len(assignment_columns) != 1:
        raise ValueError(
            f"Expected one assignment column in {demux}; "
            f"found {assignment_columns}"
        )

    assignment_column = assignment_columns[0]
    metadata[barcode_column] = metadata[barcode_column].astype(str)
    metadata[assignment_column] = (
        metadata[assignment_column].fillna("missing").astype(str).str.strip()
    )

    duplicate_rows = int(metadata[barcode_column].duplicated().sum())
    conflicting = int(
        metadata.groupby(barcode_column)[assignment_column]
        .nunique()
        .gt(1)
        .sum()
    )

    metadata_barcodes = set(metadata[barcode_column])
    matched = expression_barcodes & metadata_barcodes
    expression_only = expression_barcodes - metadata_barcodes
    metadata_only = metadata_barcodes - expression_barcodes

    # Preserve the original assignment labels and classify them.
    assignment_counts = (
        metadata[assignment_column]
        .value_counts(dropna=False)
        .rename_axis("assignment")
        .reset_index(name="barcode_rows")
    )

    def classify(value):
        value = str(value).strip()
        if re.fullmatch(r"\d+PCW(?:_\d+)?", value, flags=re.I):
            return "developmental_stage"
        if value.lower() == "unassigned":
            return "unassigned"
        if value.lower() == "doublet":
            return "doublet"
        if value.lower() in {"missing", "nan", ""}:
            return "missing"
        return "other"

    assignment_counts["classification"] = (
        assignment_counts["assignment"].map(classify)
    )
    assignment_counts.insert(0, "library", gsm)
    assignment_counts.insert(1, "assignment_column", assignment_column)
    assignment_tables.append(assignment_counts)

    stage_counts = assignment_counts[
        assignment_counts["classification"] == "developmental_stage"
    ]

    summary.append({
        "library": gsm,
        "expression_rows": expression_rows,
        "unique_expression_barcodes": len(expression_barcodes),
        "unique_features": len(features),
        "total_umi": int(total_umi),
        "metadata_rows": len(metadata),
        "unique_metadata_barcodes": len(metadata_barcodes),
        "barcode_column": barcode_column,
        "assignment_column": assignment_column,
        "matched_barcodes": len(matched),
        "expression_only_barcodes": len(expression_only),
        "metadata_only_barcodes": len(metadata_only),
        "duplicate_metadata_rows": duplicate_rows,
        "barcodes_with_conflicting_assignments": conflicting,
        "developmental_stage_rows": int(stage_counts["barcode_rows"].sum()),
        "unassigned_rows": int(
            assignment_counts.loc[
                assignment_counts["classification"] == "unassigned",
                "barcode_rows"
            ].sum()
        ),
        "doublet_rows": int(
            assignment_counts.loc[
                assignment_counts["classification"] == "doublet",
                "barcode_rows"
            ].sum()
        ),
        "feature_type_rows": str(feature_type_rows),
    })

    print(f"  Expression barcodes: {len(expression_barcodes):,}")
    print(f"  Metadata barcodes:   {len(metadata_barcodes):,}")
    print(f"  Matched barcodes:    {len(matched):,}")
    print(f"  Expression only:     {len(expression_only):,}")
    print(f"  Metadata only:       {len(metadata_only):,}")
    print(f"  Assignment column:   {assignment_column}")
    print("  Assignment counts:")
    print(assignment_counts[["assignment", "barcode_rows", "classification"]]
          .to_string(index=False))

# Save results after all four libraries have been processed.
summary_df = pd.DataFrame(summary)
assignments_df = pd.concat(assignment_tables, ignore_index=True)

summary_df.to_csv(OUT / "library_summary.tsv", sep="\t", index=False)
assignments_df.to_csv(
    OUT / "metadata_assignment_counts.tsv", sep="\t", index=False
)

print("\n" + "=" * 65)
print("AUDIT COMPLETE")
print("=" * 65)
print(summary_df.to_string(index=False))
print(f"\nResults saved in: {OUT}")
