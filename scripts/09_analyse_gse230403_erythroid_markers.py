from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

INPUT = Path("data/processed/GSE230403/GSE230403_annotated.h5ad")
OUTDIR = Path("results/erythroid_reference")
OUTDIR.mkdir(parents=True, exist_ok=True)

MARKERS = {
    "haemoglobin": [
        "HBG2", "HBG1", "HBA1", "HBA2",
        "HBB", "HBD", "HBE1"
    ],
    "other_erythroid": [
        "GYPA", "GYPB", "ALAS2", "SLC4A1",
        "AHSP", "KLF1", "TFRC", "EPOR",
        "BPGM", "CA1"
    ]
}

print("Loading dataset...")
adata = ad.read_h5ad(INPUT)

symbols = adata.var["gene_symbol"].astype(str)
symbol_to_index = {
    symbol: i
    for i, symbol in enumerate(symbols)
    if symbol and symbol != "nan"
}

available = {
    group: [g for g in genes if g in symbol_to_index]
    for group, genes in MARKERS.items()
}

print("\nAvailable markers:")
for group, genes in available.items():
    print(f"{group}: {genes}")

# Aggregate cells by cell type, retaining only annotated cells.
obs = adata.obs.copy()
obs["Celltype"] = obs["Celltype"].astype("object")
obs["PCW"] = obs["PCW"].astype("object")

annotated = obs["Celltype"].notna()
cell_types = sorted(obs.loc[annotated, "Celltype"].unique())

records = []

for cell_type in cell_types:
    indices = np.flatnonzero(
        (obs["Celltype"].to_numpy() == cell_type)
    )

    X = adata.X[indices, :]

    for group, genes in available.items():
        for gene in genes:
            j = symbol_to_index[gene]
            values = np.asarray(X[:, j].toarray()).ravel()

            records.append({
                "Celltype": cell_type,
                "marker_group": group,
                "gene": gene,
                "n_cells": len(indices),
                "n_positive": int((values > 0).sum()),
                "pct_positive": 100 * float((values > 0).mean()),
                "mean_umi_all_cells": float(values.mean()),
                "mean_umi_positive_cells": (
                    float(values[values > 0].mean())
                    if np.any(values > 0) else 0
                )
            })

result = pd.DataFrame(records)

output = OUTDIR / "erythroid_marker_expression_by_celltype.tsv"
result.to_csv(output, sep="\t", index=False)

# Summarise the number of cells expressing any marker in each group.
summary_records = []

for cell_type in cell_types:
    indices = np.flatnonzero(
        obs["Celltype"].to_numpy() == cell_type
    )
    X = adata.X[indices, :]

    for group, genes in available.items():
        gene_indices = [symbol_to_index[g] for g in genes]
        marker_matrix = X[:, gene_indices]

        positive_cells = np.asarray(
            (marker_matrix > 0).sum(axis=1)
        ).ravel() > 0

        summary_records.append({
            "Celltype": cell_type,
            "marker_group": group,
            "n_cells": len(indices),
            "n_marker_positive_cells": int(positive_cells.sum()),
            "pct_marker_positive_cells": (
                100 * positive_cells.mean()
            )
        })

summary = pd.DataFrame(summary_records)
summary.to_csv(
    OUTDIR / "erythroid_marker_summary_by_celltype.tsv",
    sep="\t",
    index=False
)

print("\n========== ERYTHROBLAST SUMMARY ==========")
print(
    summary[summary["Celltype"] == "Erythroblast"]
    .to_string(index=False)
)

print("\n========== TOP CELL TYPES: HAEMOGLOBIN ==========")
print(
    result[result["marker_group"] == "haemoglobin"]
    .groupby("Celltype")
    .apply(
        lambda x: pd.Series({
            "mean_marker_pct_positive": x["pct_positive"].mean()
        }),
        include_groups=False
    )
    .sort_values("mean_marker_pct_positive", ascending=False)
    .head(15)
)

print("\nSaved:")
print(output)
print(OUTDIR / "erythroid_marker_summary_by_celltype.tsv")
print("\nAnalysis completed.")
