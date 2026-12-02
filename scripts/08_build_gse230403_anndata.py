from pathlib import Path
import gzip

import anndata as ad
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import vstack

RAW = Path("data/raw/GSE230403")
BARCODES = Path("data/reference/gse230403_barcodes")
META_PATH = Path("data/reference/ucsc_human_fetal_pancreas/allcells_meta.tsv")
OUTPUT = Path("data/processed/GSE230403/GSE230403_annotated.h5ad")

OUTPUT.parent.mkdir(parents=True, exist_ok=True)

# Load cell-level reference annotations.
meta = pd.read_csv(META_PATH, sep="\t", dtype=str)
meta["barcode"] = meta["Cell"].str.replace(r"^HFP\d+_", "", regex=True)

if meta["Cell"].duplicated().any():
    raise ValueError("Duplicate UCSC cell IDs detected.")

matrices = []
observations = []
reference_features = None

print("========== BUILDING GSE230403 ANNData ==========")

for i in range(1, 7):
    gsm = f"GSM722160{i+3}"
    prefix = f"{gsm}_sample{i}"
    ucsc_sample = f"S{i}"

    print(f"\nProcessing {gsm} ({ucsc_sample})...")

    feature_path = RAW / f"{prefix}_features.tsv.gz"
    barcode_path = BARCODES / f"{prefix}_barcodes.tsv.gz"
    matrix_path = RAW / f"{prefix}_matrix.mtx.gz"

    # Read feature identifiers, symbols and feature types.
    features = pd.read_csv(
        feature_path,
        sep="\t",
        header=None,
        names=["gene_id", "gene_symbol", "feature_type"],
        dtype=str
    )

    if reference_features is None:
        reference_features = features.copy()
    elif not features.equals(reference_features):
        raise ValueError(f"Feature order differs in {gsm}")

    if features["gene_id"].duplicated().any():
        raise ValueError(f"Duplicate gene IDs detected in {gsm}")

    # Read barcodes in their original matrix-column order.
    with gzip.open(barcode_path, "rt") as handle:
        barcodes = [line.strip() for line in handle if line.strip()]

    # Read sparse matrix: genes x cells, then transpose to cells x genes.
    with gzip.open(matrix_path, "rb") as handle:
        matrix = mmread(handle)

    matrix = matrix.T.tocsr()
    matrix.data = matrix.data.astype(np.int32, copy=False)

    if matrix.shape != (len(barcodes), len(features)):
        raise ValueError(f"Matrix dimensions inconsistent in {gsm}")

    matrices.append(matrix)

    # Match annotations within the corresponding biological sample.
    sample_meta = meta.loc[meta["Sample"] == ucsc_sample].copy()
    sample_meta = sample_meta.set_index("barcode", drop=False)

    if sample_meta.index.duplicated().any():
        raise ValueError(f"Duplicate barcodes in UCSC {ucsc_sample}")

    matched_meta = sample_meta.reindex(barcodes)

    obs = pd.DataFrame({
        "cell_id": [f"{gsm}_{barcode}" for barcode in barcodes],
        "geo_sample": gsm,
        "ucsc_sample": ucsc_sample,
        "barcode": barcodes,
        "ucsc_cell_id": matched_meta["Cell"].to_numpy(),
        "PCW": matched_meta["PCW"].to_numpy(),
        "Sex": matched_meta["Sex"].to_numpy(),
        "Cluster": matched_meta["Cluster"].to_numpy(),
        "Celltype": matched_meta["Celltype"].to_numpy(),
        "Phase": matched_meta["Phase"].to_numpy(),
        "S_score": matched_meta["S_score"].to_numpy(),
        "G2M_score": matched_meta["G2M_score"].to_numpy(),
        "Leiden_cluster": matched_meta["Leiden_cluster"].to_numpy(),
        "nCount_RNA": matched_meta["nCount_RNA"].to_numpy(),
        "nFeature_RNA": matched_meta["nFeature_RNA"].to_numpy(),
    })

    obs["annotation_match"] = obs["ucsc_cell_id"].notna()
    obs = obs.set_index("cell_id")
    observations.append(obs)

    print(f"Cells: {len(barcodes):,}")
    print(f"Annotated: {obs['annotation_match'].sum():,}")
    print(f"Unannotated: {(~obs['annotation_match']).sum():,}")
    print(f"Non-zero expression entries: {matrix.nnz:,}")

    del matrix

# Combine matrices while preserving the original sample order.
print("\nCombining six sample matrices...")
X = vstack(matrices, format="csr", dtype=np.int32)

obs = pd.concat(observations, axis=0)

var = reference_features.copy().set_index("gene_id")
var.index.name = "gene_id"

# Create AnnData without normalization or filtering.
adata = ad.AnnData(X=X, obs=obs, var=var)

adata.uns["dataset"] = "GSE230403"
adata.uns["annotation_source"] = (
    "UCSC Cell Browser human-fetal-panc/allcells metadata"
)
adata.uns["expression_values"] = "Raw UMI counts"
adata.uns["matrix_orientation"] = "Cells x genes"

print("\n========== FINAL DATASET ==========")
print(f"Cells: {adata.n_obs:,}")
print(f"Genes: {adata.n_vars:,}")
print(f"Non-zero entries: {adata.X.nnz:,}")
print(f"Annotated cells: {adata.obs['annotation_match'].sum():,}")
print(
    "Unannotated cells: "
    f"{(~adata.obs['annotation_match']).sum():,}"
)

print("\nCell-type counts:")
print(adata.obs["Celltype"].value_counts(dropna=False).head(20))

print("\nDevelopmental-stage counts:")
print(adata.obs["PCW"].value_counts(dropna=False).sort_index())

print("\nWriting AnnData file...")
adata.write_h5ad(OUTPUT, compression="gzip")

print(f"\nSaved: {OUTPUT}")
print(f"File size: {OUTPUT.stat().st_size / 1e9:.2f} GB")
print("\nBUILD COMPLETED SUCCESSFULLY")
