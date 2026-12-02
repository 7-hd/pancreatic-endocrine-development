#!/usr/bin/env python3
"""
Calculate cell-level quality-control metrics for GSE197064.

Gene Expression and Antibody Capture counts are handled separately.
No cells are filtered at this stage.

Outputs:
    results/quality_control/cell_qc_metrics.tsv
    results/quality_control/qc_summary_by_library.tsv
    results/quality_control/qc_summary_by_stage.tsv
"""

from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(".")
DATA_DIR = ROOT / "data/processed/GSE197064"
METADATA_FILE = ROOT / "results/dataset_audit/cell_metadata.tsv"
OUT_DIR = ROOT / "results/quality_control"

OUT_DIR.mkdir(parents=True, exist_ok=True)

COLUMNS = [
    "barcode",
    "feature_id",
    "feature_name",
    "feature_type",
    "umi_count",
]

CHUNK_SIZE = 500_000

metadata = pd.read_csv(METADATA_FILE, sep="\t")

library_files = sorted(DATA_DIR.glob("*_final_matrix.csv.gz"))

if not library_files:
    raise FileNotFoundError(f"No expression matrices found in {DATA_DIR}")

all_results = []

for matrix_file in library_files:
    library = matrix_file.name.split("_")[0]
    print(f"\nProcessing {library}...")

    accumulated = None
    mitochondrial_genes = set()
    feature_types = set()

    for chunk in pd.read_csv(
        matrix_file,
        header=None,
        names=COLUMNS,
        chunksize=CHUNK_SIZE,
        dtype={
            "barcode": "string",
            "feature_id": "string",
            "feature_name": "string",
            "feature_type": "category",
            "umi_count": "int64",
        },
    ):
        feature_types.update(chunk["feature_type"].dropna().unique())

        # Keep RNA and antibody measurements separate.
        genes = chunk[
            chunk["feature_type"].eq("Gene Expression")
        ].copy()

        antibodies = chunk[
            chunk["feature_type"].eq("Antibody Capture")
        ]

        if not genes.empty:
            genes["is_mito"] = (
                genes["feature_name"].str.startswith("MT-", na=False)
            )

            mitochondrial_genes.update(
                genes.loc[genes["is_mito"], "feature_name"].dropna().unique()
            )

            genes["mitochondrial_umi"] = np.where(
                genes["is_mito"], genes["umi_count"], 0
            )

            gene_metrics = genes.groupby("barcode").agg(
                total_umi=("umi_count", "sum"),
                detected_genes=("umi_count", lambda x: (x > 0).sum()),
                mitochondrial_umi=("mitochondrial_umi", "sum"),
            )

        else:
            gene_metrics = pd.DataFrame(
                columns=[
                    "total_umi",
                    "detected_genes",
                    "mitochondrial_umi",
                ]
            )

        if not antibodies.empty:
            antibody_metrics = antibodies.groupby("barcode")["umi_count"].sum()
            antibody_metrics.name = "antibody_capture_umi"
        else:
            antibody_metrics = pd.Series(dtype="int64", name="antibody_capture_umi")

        chunk_metrics = gene_metrics.join(antibody_metrics, how="outer")

        if accumulated is None:
            accumulated = chunk_metrics
        else:
            accumulated = accumulated.add(chunk_metrics, fill_value=0)

    if accumulated is None:
        raise ValueError(f"No counts found in {matrix_file}")

    accumulated = accumulated.fillna(0).reset_index()
    accumulated["library"] = library

    # Ensure count columns are integers.
    count_columns = [
        "total_umi",
        "detected_genes",
        "mitochondrial_umi",
        "antibody_capture_umi",
    ]

    for column in count_columns:
        if column not in accumulated:
            accumulated[column] = 0
        accumulated[column] = accumulated[column].astype("int64")

    accumulated["mitochondrial_pct"] = np.where(
        accumulated["total_umi"] > 0,
        accumulated["mitochondrial_umi"] / accumulated["total_umi"] * 100,
        np.nan,
    )

    print(f"  Expression barcodes: {len(accumulated):,}")
    print(f"  Mitochondrial genes: {len(mitochondrial_genes)}")
    print(f"  Feature types: {sorted(map(str, feature_types))}")

    all_results.append(accumulated)

qc = pd.concat(all_results, ignore_index=True)

# Join the previously prepared metadata without discarding unmatched cells.
qc = qc.merge(
    metadata,
    on=["library", "barcode"],
    how="left",
    validate="one_to_one",
)

qc["metadata_match"] = qc["metadata_match"].fillna(False)

# Save all cells. No QC thresholds or filtering are applied here.
qc.to_csv(
    OUT_DIR / "cell_qc_metrics.tsv",
    sep="\t",
    index=False,
)

# Descriptive summaries; these are not filtering thresholds.
summary_columns = [
    "total_umi",
    "detected_genes",
    "mitochondrial_pct",
    "antibody_capture_umi",
]

def summarise(data, grouping):
    rows = []

    for keys, group in data.groupby(grouping, dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)

        row = dict(zip(grouping, keys))
        row["cells"] = len(group)

        for metric in summary_columns:
            values = group[metric].dropna()

            row[f"{metric}_median"] = values.median()
            row[f"{metric}_q25"] = values.quantile(0.25)
            row[f"{metric}_q75"] = values.quantile(0.75)

        rows.append(row)

    return pd.DataFrame(rows)


summarise(qc, ["library"]).to_csv(
    OUT_DIR / "qc_summary_by_library.tsv",
    sep="\t",
    index=False,
)

stage_data = qc[qc["developmental_stage"].notna()]

summarise(stage_data, ["developmental_stage"]).to_csv(
    OUT_DIR / "qc_summary_by_stage.tsv",
    sep="\t",
    index=False,
)

print("\nQC METRICS CREATED")
print(f"Total expression barcodes: {len(qc):,}")
print(f"Cells with metadata matches: {qc['metadata_match'].sum():,}")
print(f"Cells with RNA counts: {(qc['total_umi'] > 0).sum():,}")
print(f"Output directory: {OUT_DIR}")

print("\nMedian QC metrics by library:")
print(
    qc.groupby("library")[
        ["total_umi", "detected_genes", "mitochondrial_pct"]
    ].median().round(2).to_string()
)
