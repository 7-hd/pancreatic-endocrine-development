#!/usr/bin/env python3

"""Analyse pancreatic marker expression after accounting for library size.

Uses Script 17 cell-level marker counts. No cells are filtered or removed.
Normalisation is marker UMIs / total UMIs * 10,000.
"""

from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[1]

INPUT = ROOT / (
    "results/pancreatic_signal_diagnostics/"
    "joint_erythroid_pancreatic_cell_metrics.tsv.gz"
)

OUT = ROOT / "results/pancreatic_signal_diagnostics"
FIG = ROOT / "figures/pancreatic_signal_diagnostics"
DOC = ROOT / "docs/14_gse230403_library_size_adjusted_signal.md"

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
DOC.parent.mkdir(parents=True, exist_ok=True)


ERYTHROID = [
    "HBA1", "HBA2", "HBB", "HBG1", "HBG2",
    "GYPA", "GYPB", "ALAS2", "AHSP", "KLF1",
    "SLC4A1", "TFRC", "EPOR", "BPGM", "CA1",
]

MODULES = {
    "endocrine": ["INS", "GCG", "SST", "PPY"],
    "exocrine": ["CPA1", "PRSS1", "CTRB1", "AMY2A", "REG1A"],
    "progenitor": [
        "PDX1", "NKX6-1", "NKX2-2", "NEUROG3",
        "FOXA2", "GATA6", "HNF1B", "EPCAM",
    ],
    "ductal": ["KRT19", "SOX9", "EPCAM", "HNF1B"],
}

GENES_OF_INTEREST = [
    "CPA1", "PRSS1", "CTRB1", "AMY2A", "REG1A",
    "INS", "GCG", "SST", "PPY",
    "PDX1", "NKX6-1", "NKX2-2", "NEUROG3",
    "KRT19", "SOX9",
]

MODULE_GENES = list(dict.fromkeys(
    gene for genes in MODULES.values() for gene in genes
))

ALL_GENES = list(dict.fromkeys(ERYTHROID + MODULE_GENES))

SAMPLE_COLUMN = "geo_sample"
CELLTYPE_COLUMN = "Celltype"
TOTAL_COLUMN = "total_umi_matrix"


def write_tsv(df, path):
    df.to_csv(path, sep="\t", index=False)


def markdown_table(df, max_rows=40):
    if df.empty:
        return "_No rows available._"

    df = df.head(max_rows)
    cols = list(df.columns)

    def fmt(x):
        if pd.isna(x):
            return ""
        if isinstance(x, (float, np.floating)):
            return f"{x:.3f}"
        return str(x).replace("|", "\\|").replace("\n", " ")

    lines = [
        "| " + " | ".join(cols) + " |",
        "| " + " | ".join(["---"] * len(cols)) + " |",
    ]
    for _, row in df.iterrows():
        lines.append("| " + " | ".join(fmt(row[c]) for c in cols) + " |")
    return "\n".join(lines)


print("=" * 76)
print("SCRIPT 18: LIBRARY-SIZE-ADJUSTED PANCREATIC MARKER ANALYSIS")
print("=" * 76)

if not INPUT.exists():
    raise FileNotFoundError(
        f"Script 17 output not found: {INPUT}\n"
        "Run Script 17 successfully before running Script 18."
    )

df = pd.read_csv(INPUT, sep="\t", low_memory=False)

required = [TOTAL_COLUMN, CELLTYPE_COLUMN]
missing_required = [c for c in required if c not in df.columns]
if missing_required:
    raise KeyError(f"Missing required columns: {missing_required}")

if SAMPLE_COLUMN not in df.columns:
    if "ucsc_sample" in df.columns:
        SAMPLE_COLUMN = "ucsc_sample"
    else:
        raise KeyError("Neither geo_sample nor ucsc_sample is available.")

df[CELLTYPE_COLUMN] = df[CELLTYPE_COLUMN].fillna("Unannotated").astype(str)
df[SAMPLE_COLUMN] = df[SAMPLE_COLUMN].astype(str)
df[TOTAL_COLUMN] = pd.to_numeric(df[TOTAL_COLUMN], errors="coerce")

df = df[df[TOTAL_COLUMN] > 0].copy()

available_genes = [
    gene for gene in ALL_GENES if f"{gene}_umi" in df.columns
]
missing_genes = sorted(set(ALL_GENES) - set(available_genes))

print(f"Cells with positive total UMIs: {len(df):,}")
print(f"Samples: {df[SAMPLE_COLUMN].nunique()}")
print(f"Cell types: {df[CELLTYPE_COLUMN].nunique()}")
print(f"Available selected genes: {len(available_genes)}")
print(f"Missing selected genes: {missing_genes or 'None'}")


# ---------------------------------------------------------------------
# 1. Per-gene normalisation
# ---------------------------------------------------------------------

for gene in available_genes:
    raw_col = f"{gene}_umi"
    norm_col = f"{gene}_per_10k"

    df[raw_col] = pd.to_numeric(df[raw_col], errors="coerce").fillna(0)
    df[norm_col] = df[raw_col] / df[TOTAL_COLUMN] * 10000


# ---------------------------------------------------------------------
# 2. Module-level counts and normalised expression
# ---------------------------------------------------------------------

for module, genes in MODULES.items():
    genes = [g for g in genes if f"{g}_umi" in df.columns]

    raw_columns = [f"{g}_umi" for g in genes]
    norm_columns = [f"{g}_per_10k" for g in genes]

    df[f"{module}_raw_umi"] = df[raw_columns].sum(axis=1)
    df[f"{module}_per_10k"] = df[norm_columns].sum(axis=1)
    df[f"{module}_genes_positive"] = (df[raw_columns] > 0).sum(axis=1)
    df[f"{module}_genes_ge5"] = (df[raw_columns] >= 5).sum(axis=1)

erythroid_columns = [
    f"{g}_umi" for g in ERYTHROID if f"{g}_umi" in df.columns
]
erythroid_norm_columns = [
    f"{g}_per_10k" for g in ERYTHROID if f"{g}_per_10k" in df.columns
]

df["erythroid_raw_umi"] = df[erythroid_columns].sum(axis=1)
df["erythroid_per_10k"] = df[erythroid_norm_columns].sum(axis=1)
df["erythroid_genes_positive"] = (df[erythroid_columns] > 0).sum(axis=1)

# Combined pancreatic module is the sum of the four module panels.
# Genes shared between modules (EPCAM and HNF1B) are counted once here.
unique_pancreatic_genes = [
    g for g in MODULE_GENES if f"{g}_umi" in df.columns
]
pancreatic_raw_columns = [f"{g}_umi" for g in unique_pancreatic_genes]
pancreatic_norm_columns = [f"{g}_per_10k" for g in unique_pancreatic_genes]

df["pancreatic_unique_raw_umi"] = df[pancreatic_raw_columns].sum(axis=1)
df["pancreatic_unique_per_10k"] = df[pancreatic_norm_columns].sum(axis=1)
df["pancreatic_unique_genes_positive"] = (
    df[pancreatic_raw_columns] > 0
).sum(axis=1)


# ---------------------------------------------------------------------
# 3. Cell-level output
# ---------------------------------------------------------------------

cell_output_columns = [
    c for c in [
        "cell_id", SAMPLE_COLUMN, "ucsc_sample", "PCW",
        CELLTYPE_COLUMN, "annotation_match",
        TOTAL_COLUMN, "nCount_RNA", "nFeature_RNA",
        "erythroid_raw_umi", "erythroid_per_10k",
        "erythroid_genes_positive",
        "pancreatic_unique_raw_umi", "pancreatic_unique_per_10k",
        "pancreatic_unique_genes_positive",
        "endocrine_raw_umi", "endocrine_per_10k",
        "exocrine_raw_umi", "exocrine_per_10k",
        "progenitor_raw_umi", "progenitor_per_10k",
        "ductal_raw_umi", "ductal_per_10k",
    ] if c in df.columns
]

for gene in available_genes:
    cell_output_columns.extend([
        f"{gene}_umi", f"{gene}_per_10k"
    ])

cell_output = df[cell_output_columns].copy()
cell_output.to_csv(
    OUT / "library_size_adjusted_cell_metrics.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip",
)


# ---------------------------------------------------------------------
# 4. Gene-level summary by cell type
# ---------------------------------------------------------------------

gene_rows = []

for celltype, group in df.groupby(CELLTYPE_COLUMN, dropna=False):
    for gene in available_genes:
        raw = group[f"{gene}_umi"]
        norm = group[f"{gene}_per_10k"]

        positive_norm = norm[raw > 0]
        gene_rows.append({
            "Celltype": celltype,
            "gene": gene,
            "n_cells": len(group),
            "pct_positive": (raw > 0).mean() * 100,
            "pct_ge5_raw_umi": (raw >= 5).mean() * 100,
            "pct_ge10_raw_umi": (raw >= 10).mean() * 100,
            "median_raw_umi": raw.median(),
            "median_normalised_per_10k_all_cells": norm.median(),
            "mean_normalised_per_10k_all_cells": norm.mean(),
            "median_normalised_per_10k_positive_cells": (
                positive_norm.median() if len(positive_norm) else np.nan
            ),
        })

gene_summary = pd.DataFrame(gene_rows)
write_tsv(
    gene_summary,
    OUT / "library_size_adjusted_gene_summary_by_celltype.tsv",
)


# ---------------------------------------------------------------------
# 5. Module-level summary by cell type
# ---------------------------------------------------------------------

module_rows = []

for celltype, group in df.groupby(CELLTYPE_COLUMN, dropna=False):
    for module in MODULES:
        raw = group[f"{module}_raw_umi"]
        norm = group[f"{module}_per_10k"]

        module_rows.append({
            "Celltype": celltype,
            "module": module,
            "n_cells": len(group),
            "pct_module_ge5_raw_umi": (raw >= 5).mean() * 100,
            "pct_module_ge10_raw_umi": (raw >= 10).mean() * 100,
            "median_module_raw_umi": raw.median(),
            "median_module_per_10k": norm.median(),
            "mean_module_per_10k": norm.mean(),
            "median_module_per_10k_positive": (
                norm[raw > 0].median() if (raw > 0).any() else np.nan
            ),
        })

module_summary = pd.DataFrame(module_rows)
write_tsv(
    module_summary,
    OUT / "library_size_adjusted_module_summary_by_celltype.tsv",
)


# ---------------------------------------------------------------------
# 6. Erythroblast sample-level summary
# ---------------------------------------------------------------------

ery = df[df[CELLTYPE_COLUMN] == "Erythroblast"].copy()

sample_rows = []

for sample, group in ery.groupby(SAMPLE_COLUMN):
    row = {
        SAMPLE_COLUMN: sample,
        "n_erythroblasts": len(group),
        "median_total_umi": group[TOTAL_COLUMN].median(),
        "median_erythroid_per_10k": group["erythroid_per_10k"].median(),
        "median_pancreatic_per_10k": (
            group["pancreatic_unique_per_10k"].median()
        ),
        "mean_pancreatic_per_10k": (
            group["pancreatic_unique_per_10k"].mean()
        ),
    }

    for module in MODULES:
        row[f"{module}_median_per_10k"] = (
            group[f"{module}_per_10k"].median()
        )
        row[f"{module}_mean_per_10k"] = (
            group[f"{module}_per_10k"].mean()
        )

    for gene in [
        "CPA1", "PRSS1", "INS", "GCG", "SST",
    ]:
        if f"{gene}_per_10k" in group.columns:
            row[f"{gene}_median_per_10k"] = (
                group[f"{gene}_per_10k"].median()
            )
            row[f"{gene}_pct_ge5_raw"] = (
                (group[f"{gene}_umi"] >= 5).mean() * 100
            )

    sample_rows.append(row)

ery_sample_summary = pd.DataFrame(sample_rows)
write_tsv(
    ery_sample_summary,
    OUT / "erythroblast_library_adjusted_summary_by_sample.tsv",
)


# ---------------------------------------------------------------------
# 7. Within-sample, library-size-bin comparison
# ---------------------------------------------------------------------

# Divide cells into within-sample total-UMI deciles. This compares
# erythroblasts with other cell types at broadly similar library sizes.
df["depth_bin"] = np.nan

for sample, indices in df.groupby(SAMPLE_COLUMN).groups.items():
    values = df.loc[indices, TOTAL_COLUMN]
    ranks = values.rank(method="first", pct=True)
    bins = np.ceil(ranks * 10).clip(1, 10).astype(int)
    df.loc[indices, "depth_bin"] = bins

df["depth_group"] = np.where(
    df[CELLTYPE_COLUMN] == "Erythroblast",
    "Erythroblast",
    "Other cell types",
)

depth_summary = (
    df.groupby(
        [SAMPLE_COLUMN, "depth_bin", "depth_group"],
        observed=True,
    )
    .agg(
        n_cells=("cell_id", "size"),
        median_total_umi=(TOTAL_COLUMN, "median"),
        median_pancreatic_per_10k=("pancreatic_unique_per_10k", "median"),
        mean_pancreatic_per_10k=("pancreatic_unique_per_10k", "mean"),
        median_endocrine_per_10k=("endocrine_per_10k", "median"),
        median_exocrine_per_10k=("exocrine_per_10k", "median"),
        median_progenitor_per_10k=("progenitor_per_10k", "median"),
        median_ductal_per_10k=("ductal_per_10k", "median"),
    )
    .reset_index()
)

write_tsv(
    depth_summary,
    OUT / "within_sample_library_depth_bin_summary.tsv",
)

# Retain only sample/decile strata containing both groups.
value_columns = [
    "median_pancreatic_per_10k",
    "mean_pancreatic_per_10k",
    "median_endocrine_per_10k",
    "median_exocrine_per_10k",
    "median_progenitor_per_10k",
    "median_ductal_per_10k",
]

wide_parts = []

for value in value_columns:
    part = depth_summary.pivot_table(
        index=[SAMPLE_COLUMN, "depth_bin"],
        columns="depth_group",
        values=value,
        aggfunc="first",
    ).reset_index()

    if (
        "Erythroblast" in part.columns
        and "Other cell types" in part.columns
    ):
        part = part.dropna(
            subset=["Erythroblast", "Other cell types"]
        )
        part = part.rename(columns={
            "Erythroblast": f"erythroblast_{value}",
            "Other cell types": f"other_{value}",
        })
        wide_parts.append(part)

if wide_parts:
    depth_comparison = wide_parts[0]
    for part in wide_parts[1:]:
        depth_comparison = depth_comparison.merge(
            part,
            on=[SAMPLE_COLUMN, "depth_bin"],
            how="outer",
        )
else:
    depth_comparison = pd.DataFrame()

write_tsv(
    depth_comparison,
    OUT / "within_sample_depth_matched_erythroblast_comparison.tsv",
)


# ---------------------------------------------------------------------
# 8. Association between total UMI count and normalised signal
# ---------------------------------------------------------------------

correlation_rows = []

for celltype, group in df.groupby(CELLTYPE_COLUMN):
    if len(group) < 10:
        continue

    x = np.log10(group[TOTAL_COLUMN].clip(lower=1))

    for module in [
        "endocrine", "exocrine", "progenitor", "ductal"
    ]:
        y = group[f"{module}_per_10k"]

        valid = x.notna() & y.notna()
        if valid.sum() < 10 or y[valid].nunique() < 2:
            rho, pvalue = np.nan, np.nan
        else:
            rho, pvalue = spearmanr(x[valid], y[valid])

        correlation_rows.append({
            "Celltype": celltype,
            "module": module,
            "n_cells": int(valid.sum()),
            "spearman_rho_log10_total_umi_vs_normalised_module": rho,
            "p_value": pvalue,
        })

correlation_summary = pd.DataFrame(correlation_rows)
write_tsv(
    correlation_summary,
    OUT / "library_size_module_correlations_by_celltype.tsv",
)


# ---------------------------------------------------------------------
# 9. Figures
# ---------------------------------------------------------------------

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# Figure 8: heatmap of median normalised expression for selected genes.
selected_celltypes = [
    "Erythroblast",
    "Alpha", "Beta", "Delta",
    "Acinar Immature", "Acinar Maturing",
    "Acinar Progenitor", "Acinar Secretory",
    "Pancreatic Progenitor",
    "Ductal Immature", "Ductal Maturing",
    "Ductal Proliferating",
]

selected_celltypes = [
    c for c in selected_celltypes
    if c in set(gene_summary["Celltype"])
]

heat_genes = [
    g for g in GENES_OF_INTEREST
    if g in available_genes
]

heat = gene_summary[
    gene_summary["Celltype"].isin(selected_celltypes)
    & gene_summary["gene"].isin(heat_genes)
].pivot(
    index="Celltype",
    columns="gene",
    values="median_normalised_per_10k_all_cells",
)

heat = heat.reindex(index=selected_celltypes, columns=heat_genes)

fig, ax = plt.subplots(
    figsize=(max(9, len(heat_genes) * 0.65),
             max(5, len(selected_celltypes) * 0.38))
)

matrix = np.log1p(heat.fillna(0).to_numpy())
im = ax.imshow(matrix, aspect="auto")
ax.set_xticks(np.arange(len(heat_genes)))
ax.set_xticklabels(heat_genes, rotation=45, ha="right")
ax.set_yticks(np.arange(len(selected_celltypes)))
ax.set_yticklabels(selected_celltypes)
ax.set_title("Median pancreatic marker expression per 10,000 UMIs")
cbar = fig.colorbar(im, ax=ax)
cbar.set_label("log(1 + median normalised expression)")
fig.tight_layout()

for suffix in ["png", "pdf", "svg"]:
    fig.savefig(FIG / f"figure8_library_adjusted_gene_heatmap.{suffix}")
plt.close(fig)


# Figure 9: module-level normalised expression by cell type.
plot_modules = ["endocrine", "exocrine", "progenitor", "ductal"]
plot_celltypes = [
    "Erythroblast", "Alpha", "Beta", "Delta",
    "Acinar Immature", "Acinar Maturing",
    "Pancreatic Progenitor",
    "Ductal Immature", "Ductal Maturing",
]
plot_celltypes = [
    c for c in plot_celltypes
    if c in set(module_summary["Celltype"])
]

fig, axes = plt.subplots(2, 2, figsize=(12, 8))
for ax, module in zip(axes.flat, plot_modules):
    subset = module_summary[
        (module_summary["module"] == module)
        & module_summary["Celltype"].isin(plot_celltypes)
    ].copy()

    subset = subset.set_index("Celltype").reindex(plot_celltypes).dropna(
        subset=["median_module_per_10k"]
    )

    ax.barh(
        subset.index,
        subset["median_module_per_10k"],
    )
    ax.set_title(module.capitalize())
    ax.set_xlabel("Median module expression per 10,000 UMIs")
    ax.invert_yaxis()

fig.suptitle("Library-size-adjusted pancreatic module expression")
fig.tight_layout()

for suffix in ["png", "pdf", "svg"]:
    fig.savefig(FIG / f"figure9_library_adjusted_module_comparison.{suffix}")
plt.close(fig)


# Figure 10: normalised module signal across erythroblast samples.
if not ery_sample_summary.empty:
    fig, ax = plt.subplots(figsize=(9, 5))

    x = np.arange(len(ery_sample_summary))
    width = 0.19

    for i, module in enumerate(plot_modules):
        column = f"{module}_median_per_10k"
        if column not in ery_sample_summary:
            continue
        ax.bar(
            x + (i - 1.5) * width,
            ery_sample_summary[column],
            width,
            label=module.capitalize(),
        )

    ax.set_xticks(x)
    ax.set_xticklabels(
        ery_sample_summary[SAMPLE_COLUMN].astype(str),
        rotation=35,
        ha="right",
    )
    ax.set_ylabel("Median module expression per 10,000 UMIs")
    ax.set_title("Normalised pancreatic marker modules in erythroblasts")
    ax.legend(frameon=False)
    fig.tight_layout()

    for suffix in ["png", "pdf", "svg"]:
        fig.savefig(FIG / f"figure10_erythroblast_normalised_sample_signal.{suffix}")
    plt.close(fig)


# Figure 11: within-sample depth-bin comparison.
if not depth_comparison.empty:
    fig, ax = plt.subplots(figsize=(8, 5))

    x = np.arange(len(depth_comparison))
    eryth_col = "erythroblast_median_pancreatic_per_10k"
    other_col = "other_median_pancreatic_per_10k"

    if eryth_col in depth_comparison and other_col in depth_comparison:
        ax.scatter(
            depth_comparison[other_col],
            depth_comparison[eryth_col],
            alpha=0.75,
        )

        max_value = np.nanmax(
            depth_comparison[[eryth_col, other_col]].to_numpy()
        )
        ax.plot([0, max_value], [0, max_value], linestyle="--")

        ax.set_xlabel("Other cell types: median pancreatic expression per 10k")
        ax.set_ylabel("Erythroblasts: median pancreatic expression per 10k")
        ax.set_title(
            "Within-sample, similar-library-size comparison"
        )
        fig.tight_layout()

        for suffix in ["png", "pdf", "svg"]:
            fig.savefig(
                FIG / f"figure11_depth_matched_pancreatic_expression.{suffix}"
            )
    plt.close(fig)


# ---------------------------------------------------------------------
# 10. Report
# ---------------------------------------------------------------------

ery_gene = gene_summary[
    gene_summary["Celltype"] == "Erythroblast"
].copy()

ery_module = module_summary[
    module_summary["Celltype"] == "Erythroblast"
].copy()

ery_corr = correlation_summary[
    correlation_summary["Celltype"] == "Erythroblast"
].copy()

report = f"""# Library-size-adjusted pancreatic marker signal in GSE230403

## Aim

This analysis examines whether the unexpected pancreatic marker signal
observed in annotated erythroblasts persists after accounting for differences
in total observed UMIs.

## Normalisation

For each gene and cell:

`normalised expression = gene UMIs / total cell UMIs * 10,000`

Module expression is calculated by summing the normalised expression of the
genes in that module. Shared genes in separate modules are counted in each
module, but are counted only once in the combined pancreatic panel.

Normalisation accounts for differences in total library size in a simple
descriptive way. It does not correct ambient RNA, remove multiplets, or
establish cell identity.

## Erythroblast gene-level results

{markdown_table(
    ery_gene.sort_values(
        "median_normalised_per_10k_all_cells",
        ascending=False
    ),
    max_rows=40
)}

## Erythroblast module-level results

{markdown_table(ery_module, max_rows=20)}

## Erythroblast sample-level results

{markdown_table(ery_sample_summary, max_rows=20)}

## Correlation with total UMI count

{markdown_table(ery_corr, max_rows=20)}

## Similar-library-size comparison

Cells were assigned to within-sample total-UMI deciles. Erythroblasts were
compared with all other annotated cell types within the same sample and
decile. Only strata containing both groups were retained.

{markdown_table(depth_comparison, max_rows=40)}

## Interpretation

A reduction in the apparent erythroblast signal after normalisation would
suggest that library size contributes to the raw-count difference. Persistence
of the signal after normalisation would indicate that library size alone does
not explain it.

The within-sample depth-bin comparison provides an additional descriptive
check, but it is not a formal matched-cell experiment. The other-cell-type
group contains multiple biological populations with different expression
profiles.

Ambient RNA, multiplets, cell annotation, and biological expression remain
possible explanations. This analysis cannot distinguish these causes by
itself. Cells are nested within samples, so the six samples—not the individual
cells—remain the relevant independent units for sample-level inference.

## Output files

- `results/pancreatic_signal_diagnostics/library_size_adjusted_cell_metrics.tsv.gz`
- `results/pancreatic_signal_diagnostics/library_size_adjusted_gene_summary_by_celltype.tsv`
- `results/pancreatic_signal_diagnostics/library_size_adjusted_module_summary_by_celltype.tsv`
- `results/pancreatic_signal_diagnostics/erythroblast_library_adjusted_summary_by_sample.tsv`
- `results/pancreatic_signal_diagnostics/within_sample_library_depth_bin_summary.tsv`
- `results/pancreatic_signal_diagnostics/within_sample_depth_matched_erythroblast_comparison.tsv`
- `results/pancreatic_signal_diagnostics/library_size_module_correlations_by_celltype.tsv`
- Figures 8–11 in `figures/pancreatic_signal_diagnostics/`
"""

DOC.write_text(report, encoding="utf-8")

print("\n" + "=" * 76)
print("KEY ERYTHROBLAST NORMALISED RESULTS")
print("=" * 76)

print("\nGene-level results:")
gene_display = [
    "gene", "pct_positive", "pct_ge5_raw_umi",
    "median_normalised_per_10k_all_cells",
    "mean_normalised_per_10k_all_cells",
]
print(
    ery_gene[gene_display]
    .sort_values("median_normalised_per_10k_all_cells", ascending=False)
    .to_string(index=False)
)

print("\nModule-level results:")
print(
    ery_module[
        [
            "module", "pct_module_ge5_raw_umi",
            "pct_module_ge10_raw_umi",
            "median_module_per_10k",
            "mean_module_per_10k",
        ]
    ].to_string(index=False)
)

print("\nSample-level results:")
print(ery_sample_summary.to_string(index=False))

print("\nDepth-matched strata available:", len(depth_comparison))

print("\nSaved report:", DOC)
print("Script 18 completed.")
