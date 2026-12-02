from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

INPUT = Path("data/processed/GSE230403/GSE230403_annotated.h5ad")
OUT = Path("results/erythroid_reference")
FIG = Path("figures/erythroid_reference")
DOC = Path("docs/08_gse230403_erythroid_reference.md")

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
DOC.parent.mkdir(parents=True, exist_ok=True)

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


def markdown_table(frame):
    """Create Markdown tables without requiring tabulate."""
    frame = frame.fillna("")
    columns = [str(c) for c in frame.columns]

    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |"
    ]

    for row in frame.itertuples(index=False, name=None):
        values = [
            str(value).replace("|", "\\|").replace("\n", " ")
            for value in row
        ]
        lines.append("| " + " | ".join(values) + " |")

    return "\n".join(lines)


def save_table(frame, filename):
    path = OUT / filename
    frame.to_csv(path, sep="\t", index=False)
    print(f"Saved table: {path}")


print("\n========== GSE230403 ERYTHROID ANALYSIS ==========")

# 1. Load data
print("\nLoading AnnData...")
adata = ad.read_h5ad(INPUT)

if not sp.issparse(adata.X):
    raise TypeError("Expected sparse raw-count matrix.")

print("Dataset:", adata.shape)

# 2. Aggregate duplicate gene symbols
print("\nAggregating gene symbols...")

symbols = adata.var["gene_symbol"].astype("string").str.strip()

valid = (
    symbols.notna()
    & (symbols != "")
    & (symbols.str.lower() != "nan")
)

positions = np.flatnonzero(valid.to_numpy())
feature_symbols = symbols.iloc[positions].astype(str)

unique_symbols = pd.Index(
    sorted(feature_symbols.unique()),
    name="gene_symbol"
)

codes = unique_symbols.get_indexer(feature_symbols)

aggregation = sp.csr_matrix(
    (
        np.ones(len(positions), dtype=np.int8),
        (positions, codes)
    ),
    shape=(adata.n_vars, len(unique_symbols))
)

X = (adata.X @ aggregation).tocsr()

symbol_index = {
    gene: i for i, gene in enumerate(unique_symbols)
}

available = {
    group: [gene for gene in genes if gene in symbol_index]
    for group, genes in MARKERS.items()
}

for group, genes in available.items():
    print(f"{group}: {genes}")

# Marker availability table
availability = pd.DataFrame([
    {
        "marker_group": group,
        "gene": gene,
        "available": gene in available[group]
    }
    for group, genes in MARKERS.items()
    for gene in genes
])

save_table(availability, "erythroid_marker_availability.tsv")

all_markers = available["haemoglobin"] + available["other_erythroid"]

# 3. Retain annotated cells for cell-type comparisons
obs = adata.obs.copy()
obs["Celltype"] = obs["Celltype"].astype("object")
obs["ucsc_sample"] = obs["ucsc_sample"].astype("object")

mask = obs["Celltype"].notna().to_numpy()
obs = obs.iloc[np.flatnonzero(mask)].copy()
X = X[mask, :]

print("\nAnnotated cells:", len(obs))
print("Cell types:", obs["Celltype"].nunique())

# 4. Gene-level expression summaries
def calculate_gene_expression(group_columns, filename):
    records = []

    grouped = obs.groupby(
        group_columns,
        observed=True,
        sort=True
    ).indices

    for key, indices in grouped.items():
        if not isinstance(key, tuple):
            key = (key,)

        indices = np.asarray(indices, dtype=int)
        matrix = X[indices, :]

        for gene in all_markers:
            values = np.asarray(
                matrix[:, symbol_index[gene]].toarray()
            ).ravel()

            records.append({
                **dict(zip(group_columns, key)),
                "gene": gene,
                "marker_group": (
                    "haemoglobin"
                    if gene in available["haemoglobin"]
                    else "other_erythroid"
                ),
                "n_cells": len(indices),
                "n_positive": int((values > 0).sum()),
                "pct_positive": float((values > 0).mean() * 100),
                "mean_umi_all_cells": float(values.mean()),
                "mean_umi_positive_cells": (
                    float(values[values > 0].mean())
                    if np.any(values > 0) else 0.0
                )
            })

    result = pd.DataFrame(records)
    save_table(result, filename)
    return result


print("\nCalculating gene expression by cell type...")

by_celltype = calculate_gene_expression(
    ["Celltype"],
    "erythroid_gene_expression_by_celltype.tsv"
)

print("\nCalculating gene expression by sample and cell type...")

by_sample = calculate_gene_expression(
    ["Celltype", "ucsc_sample"],
    "erythroid_gene_expression_by_celltype_sample.tsv"
)

# 5. Co-expression analysis
def calculate_coexpression(group_columns, filename):
    records = []

    hb_idx = [symbol_index[g] for g in available["haemoglobin"]]
    other_idx = [symbol_index[g] for g in available["other_erythroid"]]

    grouped = obs.groupby(
        group_columns,
        observed=True,
        sort=True
    ).indices

    for key, indices in grouped.items():
        if not isinstance(key, tuple):
            key = (key,)

        indices = np.asarray(indices, dtype=int)
        matrix = X[indices, :]

        hb_count = np.asarray(
            (matrix[:, hb_idx] > 0).sum(axis=1)
        ).ravel()

        other_count = np.asarray(
            (matrix[:, other_idx] > 0).sum(axis=1)
        ).ravel()

        criteria = {
            "at_least_1_haemoglobin_gene": hb_count >= 1,
            "at_least_2_haemoglobin_genes": hb_count >= 2,
            "at_least_3_haemoglobin_genes": hb_count >= 3,
            "at_least_2_other_erythroid_genes": other_count >= 2,
            "at_least_3_other_erythroid_genes": other_count >= 3,
            "both_groups_at_least_2_genes": (
                (hb_count >= 2) & (other_count >= 2)
            )
        }

        for criterion, positive in criteria.items():
            records.append({
                **dict(zip(group_columns, key)),
                "criterion": criterion,
                "n_cells": len(indices),
                "n_positive": int(positive.sum()),
                "pct_positive": float(positive.mean() * 100)
            })

    result = pd.DataFrame(records)
    save_table(result, filename)
    return result


print("\nCalculating co-expression by cell type...")

coexpression = calculate_coexpression(
    ["Celltype"],
    "erythroid_coexpression_by_celltype.tsv"
)

print("\nCalculating co-expression by sample and cell type...")

coexpression_sample = calculate_coexpression(
    ["Celltype", "ucsc_sample"],
    "erythroid_coexpression_by_celltype_sample.tsv"
)

# 6. Heatmaps
sns.set_theme(style="whitegrid")

def create_heatmap(data, genes, title, filename):
    pivot = data[data["gene"].isin(genes)].pivot(
        index="Celltype",
        columns="gene",
        values="pct_positive"
    )

    pivot = pivot.loc[
        pivot.mean(axis=1).sort_values(ascending=False).index
    ]

    plt.figure(figsize=(12, max(8, len(pivot) * 0.38)))

    sns.heatmap(
        pivot,
        cmap="mako",
        vmin=0,
        vmax=100,
        linewidths=0.25,
        linecolor="white",
        cbar_kws={"label": "Cells expressing gene (%)"}
    )

    plt.title(title)
    plt.xlabel("Gene")
    plt.ylabel("Cell type")
    plt.xticks(rotation=45, ha="right")
    plt.yticks(rotation=0)
    plt.tight_layout()

    path = FIG / filename
    plt.savefig(path, dpi=300, bbox_inches="tight")
    plt.close()

    print("Saved figure:", path)


create_heatmap(
    by_celltype,
    available["haemoglobin"],
    "Haemoglobin marker expression across cell types",
    "haemoglobin_expression_heatmap.png"
)

create_heatmap(
    by_celltype,
    available["other_erythroid"],
    "Other erythroid marker expression across cell types",
    "other_erythroid_expression_heatmap.png"
)

# 7. Co-expression figure
plot_data = coexpression[
    coexpression["criterion"].isin([
        "at_least_2_haemoglobin_genes",
        "at_least_3_other_erythroid_genes",
        "both_groups_at_least_2_genes"
    ])
].copy()

plot_data["criterion"] = plot_data["criterion"].map({
    "at_least_2_haemoglobin_genes": "At least 2 haemoglobin genes",
    "at_least_3_other_erythroid_genes": "At least 3 other erythroid genes",
    "both_groups_at_least_2_genes": "At least 2 genes in both groups"
})

plt.figure(figsize=(12, 8))

sns.barplot(
    data=plot_data,
    x="pct_positive",
    y="Celltype",
    hue="criterion",
    orient="h"
)

plt.xlabel("Cells meeting co-expression criterion (%)")
plt.ylabel("Cell type")
plt.title("Erythroid marker co-expression across cell types")
plt.legend(
    title="Expression criterion",
    bbox_to_anchor=(1.02, 1),
    loc="upper left"
)
plt.tight_layout()

path = FIG / "erythroid_marker_coexpression.png"
plt.savefig(path, dpi=300, bbox_inches="tight")
plt.close()

print("Saved figure:", path)

# 8. Prepare report tables
ery_gene = by_celltype[
    by_celltype["Celltype"] == "Erythroblast"
].copy()

ery_coexpression = coexpression[
    coexpression["Celltype"] == "Erythroblast"
].copy()

ery_sample = by_sample[
    by_sample["Celltype"] == "Erythroblast"
].copy()

top_non_ery = (
    by_celltype[
        (by_celltype["marker_group"] == "haemoglobin")
        & (by_celltype["Celltype"] != "Erythroblast")
    ]
    .groupby("Celltype")["pct_positive"]
    .mean()
    .sort_values(ascending=False)
    .head(10)
    .rename("mean_gene_positive_percentage")
    .reset_index()
)

# 9. Write Markdown documentation
report = f"""# Erythroid marker expression in GSE230403

## 1. Objective

This analysis examines erythroid-associated gene expression across
annotated cell populations in the human fetal pancreas GSE230403
single-nucleus RNA-seq dataset.

The annotated erythroblast population serves as a reference for
investigating erythroid-associated expression in GSE197064.

## 2. Dataset overview

- Total cells: {adata.n_obs:,}
- Annotated cells analysed: {len(obs):,}
- Annotated cell types: {obs['Celltype'].nunique()}
- Original features: {adata.n_vars:,}
- Unique gene symbols after aggregation: {len(unique_symbols):,}
- Developmental stages: 14, 16 and 18 PCW
- Sequencing modality: snRNA-seq

Unannotated cells were retained in the AnnData object but excluded
from cell-type comparisons.

## 3. Methods

### Gene-symbol aggregation

Features sharing the same gene symbol were summed before analysis.
This ensures all corresponding Ensembl features contribute to the
gene-level expression estimate.

### Marker groups

Haemoglobin markers: {', '.join(available['haemoglobin'])}

Other erythroid-associated markers:
{', '.join(available['other_erythroid'])}

For each marker, the analysis calculated the number and percentage
of positive cells, mean UMI counts across all cells, and mean UMI
counts among positive cells.

### Co-expression

The analysis counted the number of detected haemoglobin and other
erythroid-associated genes per cell.

Criteria included at least two or three haemoglobin genes, at least
two or three other erythroid genes, and at least two genes from
both groups.

These are descriptive thresholds, not validated cell identity
classifiers.

## 4. Erythroblast marker expression

{markdown_table(ery_gene[['gene', 'marker_group', 'n_cells', 'n_positive', 'pct_positive', 'mean_umi_all_cells']].round(3))}

### Erythroblast co-expression

{markdown_table(ery_coexpression[['criterion', 'n_cells', 'n_positive', 'pct_positive']].round(3))}

### Erythroblast expression by sample

{markdown_table(ery_sample[['ucsc_sample', 'gene', 'marker_group', 'n_cells', 'n_positive', 'pct_positive']].round(3))}

## 5. Haemoglobin expression outside erythroblasts

Top non-erythroblast populations ranked by mean percentage of cells
expressing individual haemoglobin genes:

{markdown_table(top_non_ery.round(3))}

This is an average across individual genes. It is not the percentage
of cells expressing at least one haemoglobin gene.

## 6. Figures

- `../figures/erythroid_reference/haemoglobin_expression_heatmap.png`
- `../figures/erythroid_reference/other_erythroid_expression_heatmap.png`
- `../figures/erythroid_reference/erythroid_marker_coexpression.png`

## 7. Interpretation and limitations

Expression of erythroid-associated transcripts outside erythroblasts
requires cautious interpretation.

Possible explanations include ambient RNA, multiplets, biological
expression, and sample-specific technical effects. Marker detection
alone cannot distinguish these possibilities.

This is a single-nucleus dataset. Its expression characteristics
should not be assumed to be identical to those of whole-cell scRNA-seq.

The analysis is descriptive. It does not establish absolute cell
abundance, prove contamination, or demonstrate lineage relationships.

## 8. Relevance to GSE197064

GSE230403 provides an annotated reference for examining erythroid
expression patterns. It cannot independently establish the cause
of the unusual erythroid-associated signal in GSM5907968 of GSE197064.

Differences in study design, sample preparation, developmental stage,
sequencing modality and annotation must be considered.

## 9. Output files

Tables:
- `erythroid_marker_availability.tsv`
- `erythroid_gene_expression_by_celltype.tsv`
- `erythroid_gene_expression_by_celltype_sample.tsv`
- `erythroid_coexpression_by_celltype.tsv`
- `erythroid_coexpression_by_celltype_sample.tsv`

Figures:
- `haemoglobin_expression_heatmap.png`
- `other_erythroid_expression_heatmap.png`
- `erythroid_marker_coexpression.png`

Analysis script:
`scripts/11_comprehensive_gse230403_erythroid_analysis.py`

Input:
`data/processed/GSE230403/GSE230403_annotated.h5ad`

Raw UMI counts were used without normalisation, scaling, imputation
or cell filtering.
"""

DOC.write_text(report)

# 10. Final summary
print("\n========== ERYTHROBLAST CO-EXPRESSION ==========")
print(ery_coexpression.to_string(index=False))

print("\n========== TOP NON-ERYTHROBLAST POPULATIONS ==========")
print(top_non_ery.to_string(index=False))

print("\n========== COMPLETED OUTPUTS ==========")

for file in sorted(OUT.glob("*.tsv")):
    print("TABLE:", file)

for file in sorted(FIG.glob("*.png")):
    print("FIGURE:", file)

print("DOCUMENT:", DOC)
print("\nANALYSIS COMPLETED SUCCESSFULLY")
