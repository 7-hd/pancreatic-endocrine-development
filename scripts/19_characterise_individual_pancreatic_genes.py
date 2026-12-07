
#!/usr/bin/env python3

"""
Script 19
Characterise individual pancreatic-associated genes in erythroblasts.

Questions:
1. Which individual genes contribute to pancreatic-associated RNA in erythroblasts?
2. Is expression broadly distributed or concentrated in a small subset?
3. Does the signal remain after within-sample sequencing-depth matching?

Input:
    results/pancreatic_signal_diagnostics/
    joint_erythroid_pancreatic_cell_metrics.tsv.gz

Outputs:
    results/pancreatic_signal_diagnostics/individual_gene/
    figures/pancreatic_signal_diagnostics/individual_gene/
    docs/15_gse230403_individual_pancreatic_gene_characterisation.md

Important:
- Raw UMI counts and normalised expression are reported separately.
- Normalised expression = gene UMI / total UMI * 10,000.
- Depth matching uses within-sample total-UMI deciles.
- Comparisons with all other cells are descriptive, not cell-type-specific.
"""

from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import spearmanr


# ---------------------------------------------------------
# PATHS AND SETTINGS
# ---------------------------------------------------------

ROOT = Path(".")
INPUT = (
    ROOT
    / "results/pancreatic_signal_diagnostics/"
    / "joint_erythroid_pancreatic_cell_metrics.tsv.gz"
)

OUT = (
    ROOT
    / "results/pancreatic_signal_diagnostics/individual_gene"
)

FIG = (
    ROOT
    / "figures/pancreatic_signal_diagnostics/individual_gene"
)

DOC = (
    ROOT
    / "docs/15_gse230403_individual_pancreatic_gene_characterisation.md"
)

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
DOC.parent.mkdir(parents=True, exist_ok=True)

sns.set_theme(style="whitegrid", context="notebook")

GENE_GROUPS = {
    "Endocrine": ["INS", "GCG", "SST", "PPY"],
    "Exocrine": ["CPA1", "PRSS1", "CTRB1", "AMY2A"],
}

GENES = [
    gene
    for group in GENE_GROUPS.values()
    for gene in group
]

GENE_COLUMNS = {gene: f"{gene}_umi" for gene in GENES}

SAMPLE_COL = "geo_sample"
CELLTYPE_COL = "Celltype"
DEPTH_COL = "total_umi_matrix"

# Thresholds are applied to raw gene UMI counts.
THRESHOLDS = [1, 5, 10]


# ---------------------------------------------------------
# LOAD AND VALIDATE DATA
# ---------------------------------------------------------

print("\n" + "=" * 78)
print("SCRIPT 19: INDIVIDUAL PANCREATIC GENE CHARACTERISATION")
print("=" * 78)

if not INPUT.exists():
    raise FileNotFoundError(f"Input file not found: {INPUT}")

df = pd.read_csv(INPUT, sep="\t")

required = [
    "cell_id",
    SAMPLE_COL,
    CELLTYPE_COL,
    DEPTH_COL,
    "nFeature_RNA",
] + list(GENE_COLUMNS.values())

missing = [col for col in required if col not in df.columns]

if missing:
    raise ValueError(f"Missing required columns: {missing}")

print(f"\nLoaded cells: {len(df):,}")
print(f"Samples: {df[SAMPLE_COL].nunique()}")

for gene, column in GENE_COLUMNS.items():
    df[column] = pd.to_numeric(df[column], errors="coerce").fillna(0)

df[DEPTH_COL] = pd.to_numeric(df[DEPTH_COL], errors="coerce")
df["nFeature_RNA"] = pd.to_numeric(
    df["nFeature_RNA"], errors="coerce"
)

# Identify erythroblasts without assuming an exact spelling.
erythroblast_mask = (
    df[CELLTYPE_COL]
    .astype(str)
    .str.contains("erythroblast", case=False, na=False)
)

ery = df.loc[erythroblast_mask].copy()
other = df.loc[~erythroblast_mask].copy()

if len(ery) == 0:
    print("\nAvailable cell-type labels:")
    print(
        df[CELLTYPE_COL]
        .dropna()
        .astype(str)
        .value_counts()
        .to_string()
    )
    raise ValueError(
        "No erythroblasts identified. Check the cell-type annotation."
    )

print(f"Erythroblast cells: {len(ery):,}")
print(f"Other cells: {len(other):,}")

print("\nErythroblast annotation labels:")
print(
    ery[CELLTYPE_COL]
    .value_counts()
    .to_string()
)


# ---------------------------------------------------------
# NORMALISE INDIVIDUAL GENE EXPRESSION
# ---------------------------------------------------------

# Use the matrix-derived total UMI count as the denominator.
# This is not a log transformation.

valid_depth = df[DEPTH_COL].gt(0) & df[DEPTH_COL].notna()

for gene, column in GENE_COLUMNS.items():
    norm_column = f"{gene}_per_10k"

    df[norm_column] = np.where(
        valid_depth,
        df[column] / df[DEPTH_COL] * 10000,
        np.nan,
    )

norm_columns = [f"{gene}_per_10k" for gene in GENES]

ery = df.loc[erythroblast_mask].copy()
other = df.loc[~erythroblast_mask].copy()


# ---------------------------------------------------------
# 1. OVERALL INDIVIDUAL-GENE SUMMARY
# ---------------------------------------------------------

summary_rows = []

for group_name, group_genes in GENE_GROUPS.items():

    for gene in group_genes:

        raw = ery[f"{gene}_umi"]
        norm = ery[f"{gene}_per_10k"]

        row = {
            "module": group_name,
            "gene": gene,
            "n_erythroblasts": len(ery),
            "positive_cells": int((raw >= 1).sum()),
            "pct_positive": (raw >= 1).mean() * 100,
            "cells_ge5_umi": int((raw >= 5).sum()),
            "pct_ge5_umi": (raw >= 5).mean() * 100,
            "cells_ge10_umi": int((raw >= 10).sum()),
            "pct_ge10_umi": (raw >= 10).mean() * 100,
            "median_raw_umi_all_cells": raw.median(),
            "mean_raw_umi_all_cells": raw.mean(),
            "median_raw_umi_positive_cells": (
                raw[raw > 0].median() if (raw > 0).any() else 0
            ),
            "median_normalised_all_cells": norm.median(),
            "mean_normalised_all_cells": norm.mean(),
            "median_normalised_positive_cells": (
                norm[raw > 0].median() if (raw > 0).any() else 0
            ),
            "total_gene_umi": raw.sum(),
        }

        summary_rows.append(row)

gene_summary = pd.DataFrame(summary_rows)

gene_summary.to_csv(
    OUT / "individual_gene_summary_erythroblasts.tsv",
    sep="\t",
    index=False,
)

print("\n" + "-" * 70)
print("INDIVIDUAL GENE SUMMARY IN ERYTHROBLASTS")
print("-" * 70)

print(
    gene_summary[
        [
            "module",
            "gene",
            "pct_positive",
            "pct_ge5_umi",
            "pct_ge10_umi",
            "median_normalised_all_cells",
            "mean_normalised_all_cells",
        ]
    ].round(3).to_string(index=False)
)


# ---------------------------------------------------------
# 2. HOW CONCENTRATED IS THE GENE EXPRESSION?
# ---------------------------------------------------------

concentration_rows = []

for gene in GENES:

    column = f"{gene}_umi"

    # Rank all erythroblasts by raw expression of this gene.
    ranked = ery[column].sort_values(ascending=False).reset_index(drop=True)

    total = ranked.sum()

    for fraction in [0.01, 0.05, 0.10, 0.20]:

        n_top = max(1, int(np.ceil(len(ranked) * fraction)))

        top_umi = ranked.iloc[:n_top].sum()

        concentration_rows.append({
            "gene": gene,
            "top_cell_fraction": fraction,
            "top_cell_count": n_top,
            "total_gene_umi": int(total),
            "top_cells_gene_umi": int(top_umi),
            "pct_gene_umi_from_top_cells": (
                top_umi / total * 100 if total > 0 else np.nan
            ),
        })

concentration = pd.DataFrame(concentration_rows)

concentration.to_csv(
    OUT / "individual_gene_expression_concentration.tsv",
    sep="\t",
    index=False,
)

print("\n" + "-" * 70)
print("EXPRESSION CONCENTRATION")
print("-" * 70)

print(
    concentration[
        concentration["top_cell_fraction"].isin([0.01, 0.05, 0.10])
    ].pivot(
        index="gene",
        columns="top_cell_fraction",
        values="pct_gene_umi_from_top_cells",
    ).round(2).to_string()
)


# ---------------------------------------------------------
# 3. SAMPLE-LEVEL INDIVIDUAL-GENE SUMMARY
# ---------------------------------------------------------

sample_rows = []

for sample, sample_df in ery.groupby(SAMPLE_COL):

    for gene in GENES:

        raw = sample_df[f"{gene}_umi"]
        norm = sample_df[f"{gene}_per_10k"]

        sample_rows.append({
            "geo_sample": sample,
            "gene": gene,
            "n_erythroblasts": len(sample_df),
            "pct_positive": (raw >= 1).mean() * 100,
            "pct_ge5_umi": (raw >= 5).mean() * 100,
            "pct_ge10_umi": (raw >= 10).mean() * 100,
            "median_raw_umi": raw.median(),
            "mean_raw_umi": raw.mean(),
            "median_normalised_per_10k": norm.median(),
            "mean_normalised_per_10k": norm.mean(),
            "total_gene_umi": raw.sum(),
        })

sample_summary = pd.DataFrame(sample_rows)

sample_summary.to_csv(
    OUT / "individual_gene_summary_by_sample.tsv",
    sep="\t",
    index=False,
)


# ---------------------------------------------------------
# 4. ASSOCIATION WITH LIBRARY SIZE AND CELL COMPLEXITY
# ---------------------------------------------------------

correlation_rows = []

for gene in GENES:

    expression = ery[f"{gene}_per_10k"]

    for variable in [DEPTH_COL, "nFeature_RNA"]:

        valid = (
            expression.notna()
            & ery[variable].notna()
        )

        if valid.sum() >= 3:
            rho, pvalue = spearmanr(
                expression.loc[valid],
                ery.loc[valid, variable],
            )
        else:
            rho, pvalue = np.nan, np.nan

        correlation_rows.append({
            "gene": gene,
            "variable": variable,
            "n_cells": int(valid.sum()),
            "spearman_rho": rho,
            "p_value_descriptive": pvalue,
        })

correlations = pd.DataFrame(correlation_rows)

correlations.to_csv(
    OUT / "individual_gene_depth_correlations.tsv",
    sep="\t",
    index=False,
)


# ---------------------------------------------------------
# 5. WITHIN-SAMPLE DEPTH MATCHING
# ---------------------------------------------------------

# Assign total-UMI deciles independently within each sample.
# Rank first handles tied UMI values before qcut.

df["depth_bin"] = np.nan

for sample, indices in df.groupby(SAMPLE_COL).groups.items():

    sample_depth = df.loc[indices, DEPTH_COL]

    valid = sample_depth.notna() & sample_depth.gt(0)

    if valid.sum() < 10:
        continue

    ranked = sample_depth.loc[valid].rank(method="first")

    bins = pd.qcut(
        ranked,
        q=10,
        labels=False,
        duplicates="drop",
    )

    df.loc[bins.index, "depth_bin"] = bins.astype(float) + 1

df["is_erythroblast"] = erythroblast_mask.astype(bool)

matched_rows = []

for (sample, depth_bin), stratum in df.groupby(
    [SAMPLE_COL, "depth_bin"],
    observed=True,
):

    eryth_stratum = stratum.loc[stratum["is_erythroblast"]]
    other_stratum = stratum.loc[~stratum["is_erythroblast"]]

    if len(eryth_stratum) == 0 or len(other_stratum) == 0:
        continue

    for gene in GENES:

        norm_col = f"{gene}_per_10k"

        eryth_median = eryth_stratum[norm_col].median()
        other_median = other_stratum[norm_col].median()

        matched_rows.append({
            "geo_sample": sample,
            "depth_bin": depth_bin,
            "gene": gene,
            "n_erythroblasts": len(eryth_stratum),
            "n_other_cells": len(other_stratum),
            "erythroblast_median_per_10k": eryth_median,
            "other_median_per_10k": other_median,
            "paired_difference": eryth_median - other_median,
            "erythroblast_higher": eryth_median > other_median,
        })

matched = pd.DataFrame(matched_rows)

matched.to_csv(
    OUT / "individual_gene_depth_matched_strata.tsv",
    sep="\t",
    index=False,
)

matched_summary = (
    matched.groupby("gene")
    .agg(
        matched_strata=("paired_difference", "size"),
        median_erythroblast=("erythroblast_median_per_10k", "median"),
        median_other=("other_median_per_10k", "median"),
        median_paired_difference=("paired_difference", "median"),
        pct_strata_erythroblast_higher=("erythroblast_higher", "mean"),
    )
    .reset_index()
)

matched_summary["pct_strata_erythroblast_higher"] *= 100

matched_summary.to_csv(
    OUT / "individual_gene_depth_matched_summary.tsv",
    sep="\t",
    index=False,
)

# Also calculate a descriptive sample-level median paired difference.
sample_matched = (
    matched.groupby(["geo_sample", "gene"])
    .agg(
        median_paired_difference=("paired_difference", "median"),
        median_erythroblast=("erythroblast_median_per_10k", "median"),
        median_other=("other_median_per_10k", "median"),
        matched_strata=("paired_difference", "size"),
    )
    .reset_index()
)

sample_matched.to_csv(
    OUT / "individual_gene_depth_matched_by_sample.tsv",
    sep="\t",
    index=False,
)

print("\n" + "-" * 70)
print("DEPTH-MATCHED INDIVIDUAL-GENE COMPARISON")
print("-" * 70)

print(
    matched_summary.round(3).to_string(index=False)
)

print("\nMatched strata per sample:")
print(
    matched.groupby("geo_sample")["depth_bin"]
    .nunique()
    .to_string()
)


# ---------------------------------------------------------
# 6. FIGURE: GENE DETECTION FREQUENCY
# ---------------------------------------------------------

plot_df = gene_summary.melt(
    id_vars=["module", "gene"],
    value_vars=["pct_positive", "pct_ge5_umi", "pct_ge10_umi"],
    var_name="threshold",
    value_name="percentage",
)

threshold_labels = {
    "pct_positive": "At least 1 UMI",
    "pct_ge5_umi": "At least 5 UMIs",
    "pct_ge10_umi": "At least 10 UMIs",
}

plot_df["threshold"] = plot_df["threshold"].map(threshold_labels)

fig, ax = plt.subplots(figsize=(12, 6))

sns.barplot(
    data=plot_df,
    x="gene",
    y="percentage",
    hue="threshold",
    ax=ax,
)

ax.set_title("Individual pancreatic gene detection in erythroblasts")
ax.set_xlabel("Gene")
ax.set_ylabel("Erythroblasts (%)")
ax.set_ylim(0, 100)
ax.legend(title="Raw UMI threshold")

plt.xticks(rotation=35, ha="right")
plt.tight_layout()

fig.savefig(
    FIG / "figure_12_individual_gene_detection.png",
    dpi=300,
    bbox_inches="tight",
)
plt.close(fig)


# ---------------------------------------------------------
# 7. FIGURE: EXPRESSION CONCENTRATION
# ---------------------------------------------------------

concentration_plot = concentration.copy()

concentration_plot["top_cell_percentage"] = (
    concentration_plot["top_cell_fraction"] * 100
)

fig, ax = plt.subplots(figsize=(11, 6))

sns.lineplot(
    data=concentration_plot,
    x="top_cell_percentage",
    y="pct_gene_umi_from_top_cells",
    hue="gene",
    marker="o",
    ax=ax,
)

ax.set_title(
    "Concentration of individual pancreatic gene expression "
    "in erythroblasts"
)
ax.set_xlabel("Highest-expressing erythroblasts (%)")
ax.set_ylabel("Percentage of total gene UMIs")
ax.set_xlim(0, 20)
ax.set_ylim(0, 100)
ax.legend(title="Gene", bbox_to_anchor=(1.02, 1), loc="upper left")

plt.tight_layout()

fig.savefig(
    FIG / "figure_13_individual_gene_expression_concentration.png",
    dpi=300,
    bbox_inches="tight",
)
plt.close(fig)


# ---------------------------------------------------------
# 8. FIGURE: DEPTH-MATCHED INDIVIDUAL-GENE DIFFERENCES
# ---------------------------------------------------------

fig, ax = plt.subplots(figsize=(11, 6))

plot_matched = matched_summary.sort_values(
    "median_paired_difference"
)

sns.barplot(
    data=plot_matched,
    x="gene",
    y="median_paired_difference",
    hue="gene",
    legend=False,
    ax=ax,
)

ax.axhline(0, linestyle="--", linewidth=1)
ax.set_title(
    "Erythroblast versus other-cell expression "
    "after within-sample depth matching"
)
ax.set_xlabel("Gene")
ax.set_ylabel("Median paired difference per 10,000 UMIs")

plt.xticks(rotation=35, ha="right")
plt.tight_layout()

fig.savefig(
    FIG / "figure_14_individual_gene_depth_matched_difference.png",
    dpi=300,
    bbox_inches="tight",
)
plt.close(fig)


# ---------------------------------------------------------
# 9. WRITE INITIAL REPORT
# ---------------------------------------------------------

report = []

report.append("# Individual pancreatic gene characterisation in GSE230403")
report.append("")
report.append("## Objective")
report.append("")
report.append(
    "This analysis examines individual endocrine and exocrine pancreatic "
    "genes in annotated erythroblasts. It evaluates detection frequency, "
    "expression concentration, sample consistency, association with "
    "library size and within-sample depth-matched differences."
)
report.append("")

report.append("## Dataset")
report.append("")
report.append(f"- Total cells in input: {len(df):,}")
report.append(f"- Erythroblast cells: {len(ery):,}")
report.append(f"- Other cells: {len(other):,}")
report.append(f"- Samples: {df[SAMPLE_COL].nunique()}")
report.append("")

report.append("## Individual-gene expression")
report.append("")
report.append(
    "The table reports raw UMI detection thresholds and normalised "
    "expression separately. Normalised expression is gene UMI divided "
    "by total matrix UMI, multiplied by 10,000."
)
report.append("")
report.append(
    gene_summary[
        [
            "module",
            "gene",
            "pct_positive",
            "pct_ge5_umi",
            "pct_ge10_umi",
            "median_normalised_all_cells",
            "mean_normalised_all_cells",
        ]
    ].round(3).to_markdown(index=False)
)
report.append("")

report.append("## Expression concentration")
report.append("")
report.append(
    "The concentration analysis ranks erythroblasts by each gene's raw "
    "UMI count and calculates the share of total gene UMIs contributed "
    "by the highest-expressing 1%, 5%, 10% and 20% of cells. This helps "
    "distinguish broadly distributed signal from signal concentrated "
    "in a small subset."
)
report.append("")

report.append("## Within-sample depth-matched comparison")
report.append("")
report.append(
    "Cells were assigned total-UMI deciles independently within each "
    "sample. Within each sample-by-decile stratum containing both "
    "erythroblasts and other cells, median normalised gene expression "
    "was compared. The paired difference is erythroblast median minus "
    "other-cell median."
)
report.append("")
report.append(matched_summary.round(3).to_markdown(index=False))
report.append("")

report.append("## Interpretation cautions")
report.append("")
report.append(
    "- Other cells form a heterogeneous comparison group and include "
    "pancreatic cell types that naturally express these genes."
)
report.append(
    "- Depth matching uses UMI deciles, not exact one-to-one cell matching."
)
report.append(
    "- Six samples provide limited independent biological replication. "
    "Matched strata and individual cells are not independent biological "
    "replicates."
)
report.append(
    "- Low-level transcript detection alone does not establish biological "
    "expression, contamination, ambient RNA or multiplets."
)
report.append(
    "- Correlations with total UMI and detected genes are descriptive; "
    "normalisation itself can affect relationships with library size."
)
report.append("")

report.append("## Figures")
report.append("")
report.append(
    "- Figure 12: individual-gene detection thresholds."
)
report.append(
    "- Figure 13: concentration of gene UMIs among the highest-expressing cells."
)
report.append(
    "- Figure 14: depth-matched individual-gene differences."
)
report.append("")

DOC.write_text("\n".join(report) + "\n")

print("\n" + "=" * 78)
print("SCRIPT 19 COMPLETED")
print("=" * 78)

print(f"\nTables saved to: {OUT}")
print(f"Figures saved to: {FIG}")
print(f"Report saved to: {DOC}")

print("\nGenerated tables:")
for path in sorted(OUT.glob("*.tsv")):
    print(f"  {path.name}")

print("\nGenerated figures:")
for path in sorted(FIG.glob("figure_1*.png")):
    print(f"  {path.name}")

