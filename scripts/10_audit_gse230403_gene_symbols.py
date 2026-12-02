from pathlib import Path
import anndata as ad
import pandas as pd

INPUT = Path("data/processed/GSE230403/GSE230403_annotated.h5ad")
OUTDIR = Path("results/erythroid_reference")
OUTDIR.mkdir(parents=True, exist_ok=True)

print("Loading AnnData...")
adata = ad.read_h5ad(INPUT)

var = adata.var.reset_index().copy()
var = var.rename(columns={var.columns[0]: "gene_id"})

var["gene_symbol"] = var["gene_symbol"].astype("string").str.strip()

valid = var[
    var["gene_symbol"].notna()
    & (var["gene_symbol"] != "")
    & (var["gene_symbol"].str.lower() != "nan")
].copy()

counts = (
    valid.groupby("gene_symbol")
    .agg(
        n_features=("gene_id", "size"),
        gene_ids=("gene_id", lambda x: ";".join(x.astype(str)))
    )
    .reset_index()
)

duplicates = counts[counts["n_features"] > 1].copy()

summary = pd.DataFrame({
    "metric": [
        "Total features",
        "Features with valid gene symbols",
        "Unique valid gene symbols",
        "Gene symbols mapping to multiple features",
        "Features belonging to duplicated symbols"
    ],
    "value": [
        len(var),
        len(valid),
        valid["gene_symbol"].nunique(),
        len(duplicates),
        int(duplicates["n_features"].sum())
    ]
})

summary.to_csv(
    OUTDIR / "gene_symbol_audit_summary.tsv",
    sep="\t", index=False
)

duplicates.to_csv(
    OUTDIR / "duplicate_gene_symbols.tsv",
    sep="\t", index=False
)

print("\n========== GENE SYMBOL AUDIT ==========")
print(summary.to_string(index=False))

print("\n========== DUPLICATE SYMBOL EXAMPLES ==========")
print(duplicates.head(20).to_string(index=False))

print("\nSaved:")
print(OUTDIR / "gene_symbol_audit_summary.tsv")
print(OUTDIR / "duplicate_gene_symbols.tsv")
