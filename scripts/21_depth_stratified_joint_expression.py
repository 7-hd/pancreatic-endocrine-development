#!/usr/bin/env python3

"""
Script 21
Depth-stratified analysis of joint endocrine-exocrine expression
in erythroblasts from GSE230403.

Analyses:
1. Within-sample total-UMI deciles.
2. Within-sample detected-gene deciles.
3. Joint endocrine-exocrine expression across complexity groups.
4. Individual endocrine-exocrine gene pairs across complexity groups.
5. Sample-specific patterns and Spearman associations.

This is a descriptive analysis. It does not establish the biological
origin of unexpected transcripts or prove contamination or multiplets.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# PATHS AND SETTINGS
# ============================================================

INPUT = Path(
    "results/pancreatic_signal_diagnostics/"
    "joint_erythroid_pancreatic_cell_metrics.tsv.gz"
)

OUT = Path(
    "results/pancreatic_signal_diagnostics/"
    "depth_stratified_expression"
)

FIG = Path(
    "figures/pancreatic_signal_diagnostics/"
    "depth_stratified_expression"
)

DOC = Path(
    "docs/17_gse230403_depth_stratified_joint_expression.md"
)

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
DOC.parent.mkdir(parents=True, exist_ok=True)

ENDOCRINE_GENES = ["INS", "GCG", "SST", "PPY"]
EXOCRINE_GENES = ["CPA1", "PRSS1", "CTRB1", "AMY2A"]

GENE_PAIRS = [
    (e, x)
    for e in ENDOCRINE_GENES
    for x in EXOCRINE_GENES
]

THRESHOLDS = [5, 10]
N_DECILES = 10

PATTERNS = [
    "Both endocrine and exocrine",
    "Endocrine only",
    "Exocrine only",
    "Neither"
]

TERTILES = ["Low", "Intermediate", "High"]


# ============================================================
# HELPER FUNCTIONS
# ============================================================

def markdown_table(df, max_rows=100):
    """Create Markdown tables without requiring tabulate."""

    if df.empty:
        return "_No rows available._"

    display = df.head(max_rows).copy()

    columns = [str(c) for c in display.columns]

    def clean(value):
        if pd.isna(value):
            return "NA"
        if isinstance(value, (float, np.floating)):
            return f"{value:.3f}"
        return str(value).replace("|", "\\|").replace("\n", " ")

    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |"
    ]

    for _, row in display.iterrows():
        lines.append(
            "| " + " | ".join(clean(row[c]) for c in display.columns) + " |"
        )

    if len(df) > max_rows:
        lines.append(f"\n_Showing {max_rows} of {len(df)} rows._")

    return "\n".join(lines)


def median(series):
    values = pd.to_numeric(series, errors="coerce").dropna()
    return values.median() if len(values) else np.nan


def mean(series):
    values = pd.to_numeric(series, errors="coerce").dropna()
    return values.mean() if len(values) else np.nan


def save_figure(fig, filename):
    path = FIG / filename
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved figure: {path}")


def calculate_pattern(group, threshold):
    endocrine = group["endocrine_umi"] >= threshold
    exocrine = group["exocrine_umi"] >= threshold

    return {
        "both": endocrine & exocrine,
        "endocrine_only": endocrine & ~exocrine,
        "exocrine_only": ~endocrine & exocrine,
        "neither": ~endocrine & ~exocrine
    }


# ============================================================
# LOAD DATA
# ============================================================

print("\n" + "=" * 75)
print("SCRIPT 21: DEPTH-STRATIFIED JOINT EXPRESSION")
print("=" * 75)

print("\nLoading cell-level metrics...")

df = pd.read_csv(INPUT, sep="\t", low_memory=False)

required = [
    "Celltype",
    "geo_sample",
    "ucsc_sample",
    "PCW",
    "total_umi_matrix",
    "nFeature_RNA"
]

required += [
    f"{gene}_umi"
    for gene in ENDOCRINE_GENES + EXOCRINE_GENES
]

missing = [c for c in required if c not in df.columns]

if missing:
    raise ValueError(
        "Missing required columns:\n" + "\n".join(missing)
    )

print(f"Loaded {len(df):,} cells.")


# ============================================================
# SELECT ERYTHROBLASTS
# ============================================================

cells = df[
    df["Celltype"].astype("string").str.contains(
        "erythroblast", case=False, na=False
    )
].copy()

if cells.empty:
    raise ValueError("No erythroblasts were identified.")

print(f"Erythroblasts: {len(cells):,}")

numeric_columns = [
    "total_umi_matrix",
    "nFeature_RNA"
] + [
    f"{gene}_umi"
    for gene in ENDOCRINE_GENES + EXOCRINE_GENES
]

for col in numeric_columns:
    cells[col] = pd.to_numeric(
        cells[col], errors="coerce"
    ).fillna(0)

cells["library_size"] = cells["total_umi_matrix"]
cells["detected_genes"] = cells["nFeature_RNA"]

cells["endocrine_umi"] = cells[
    [f"{g}_umi" for g in ENDOCRINE_GENES]
].sum(axis=1)

cells["exocrine_umi"] = cells[
    [f"{g}_umi" for g in EXOCRINE_GENES]
].sum(axis=1)

cells["erythroid_umi"] = pd.to_numeric(
    cells["erythroid_umi"], errors="coerce"
).fillna(0)

cells["erythroid_genes_detected"] = pd.to_numeric(
    cells["erythroid_genes_detected"], errors="coerce"
).fillna(0)

cells["erythroid_supported"] = (
    (cells["erythroid_umi"] >= 5)
    & (cells["erythroid_genes_detected"] >= 3)
)

# Calculate expression patterns directly from the module totals.
for threshold in THRESHOLDS:
    result = calculate_pattern(cells, threshold)

    cells[f"both_ge{threshold}"] = result["both"]
    cells[f"endocrine_only_ge{threshold}"] = result["endocrine_only"]
    cells[f"exocrine_only_ge{threshold}"] = result["exocrine_only"]
    cells[f"neither_ge{threshold}"] = result["neither"]


# ============================================================
# WITHIN-SAMPLE COMPLEXITY DECILES
# ============================================================

print("\nAssigning within-sample complexity deciles...")

stratifications = {
    "total_umi": "library_size",
    "detected_genes": "detected_genes"
}

for name, source_column in stratifications.items():

    decile_column = f"{name}_decile"
    tertile_column = f"{name}_complexity_group"

    cells[decile_column] = np.nan

    for sample, indices in cells.groupby(
        "geo_sample", dropna=False
    ).groups.items():

        values = cells.loc[indices, source_column]

        if len(values) < 10:
            raise ValueError(
                f"Sample {sample} has fewer than 10 cells."
            )

        # Ranking first makes tied values separable for quantile assignment.
        ranks = values.rank(method="first")

        deciles = pd.qcut(
            ranks,
            q=min(N_DECILES, len(ranks)),
            labels=False
        ) + 1

        cells.loc[indices, decile_column] = deciles.astype(int)

    cells[decile_column] = cells[decile_column].astype(int)

    cells[tertile_column] = np.select(
        [
            cells[decile_column] <= 3,
            cells[decile_column].between(4, 7),
            cells[decile_column] >= 8
        ],
        TERTILES,
        default="Unclassified"
    )

    print(f"\n{name} decile assignment:")
    print(
        cells.groupby(
            ["geo_sample", decile_column],
            observed=True
        ).size().groupby(level=0).count()
    )


# ============================================================
# DECILE-LEVEL EXPRESSION SUMMARIES
# ============================================================

print("\n" + "=" * 75)
print("EXPRESSION ACROSS COMPLEXITY DECILES")
print("=" * 75)

decile_rows = []

for stratification, source_column in stratifications.items():

    decile_column = f"{stratification}_decile"

    for (sample, decile), group in cells.groupby(
        ["geo_sample", decile_column],
        observed=True
    ):

        row = {
            "stratification": stratification,
            "geo_sample": sample,
            "ucsc_sample": group["ucsc_sample"].iloc[0],
            "PCW": group["PCW"].iloc[0],
            "decile": int(decile),
            "n_cells": len(group),
            "median_library_size": median(group["library_size"]),
            "median_detected_genes": median(group["detected_genes"]),
            "median_endocrine_umi": median(group["endocrine_umi"]),
            "median_exocrine_umi": median(group["exocrine_umi"]),
            "median_erythroid_umi": median(group["erythroid_umi"]),
            "pct_erythroid_supported": (
                group["erythroid_supported"].mean() * 100
            )
        }

        for threshold in THRESHOLDS:

            result = calculate_pattern(group, threshold)

            for pattern_name, mask in result.items():
                row[f"{pattern_name}_ge{threshold}_pct"] = (
                    mask.mean() * 100
                )

        decile_rows.append(row)

decile_summary = pd.DataFrame(decile_rows)

decile_summary.to_csv(
    OUT / "complexity_decile_summary_by_sample.tsv",
    sep="\t",
    index=False
)


# ============================================================
# AVERAGE DECILE PATTERNS ACROSS SAMPLES
# ============================================================

aggregate_rows = []

percentage_columns = [
    f"{pattern}_ge{threshold}_pct"
    for threshold in THRESHOLDS
    for pattern in ["both", "endocrine_only", "exocrine_only", "neither"]
]

for (stratification, decile), group in decile_summary.groupby(
    ["stratification", "decile"]
):

    row = {
        "stratification": stratification,
        "decile": decile,
        "n_samples": group["geo_sample"].nunique(),
        "total_cells": group["n_cells"].sum()
    }

    for col in percentage_columns:
        row[f"mean_sample_{col}"] = mean(group[col])
        row[f"median_sample_{col}"] = median(group[col])

    row["mean_sample_median_library_size"] = mean(
        group["median_library_size"]
    )

    row["mean_sample_median_detected_genes"] = mean(
        group["median_detected_genes"]
    )

    aggregate_rows.append(row)

decile_across_samples = pd.DataFrame(aggregate_rows)

decile_across_samples.to_csv(
    OUT / "complexity_decile_summary_across_samples.tsv",
    sep="\t",
    index=False
)

print("\nMean sample-level joint-expression frequency by decile:")

for stratification in stratifications:

    subset = decile_across_samples[
        decile_across_samples["stratification"] == stratification
    ]

    print(f"\n{stratification.upper()}")

    print(
        subset[
            [
                "decile",
                "n_samples",
                "mean_sample_both_ge5_pct",
                "mean_sample_both_ge10_pct"
            ]
        ].to_string(index=False)
    )


# ============================================================
# LOW / INTERMEDIATE / HIGH COMPLEXITY SUMMARIES
# ============================================================

print("\n" + "=" * 75)
print("LOW, INTERMEDIATE AND HIGH COMPLEXITY")
print("=" * 75)

tertile_rows = []

for stratification in stratifications:

    group_column = f"{stratification}_complexity_group"

    for (sample, complexity_group), group in cells.groupby(
        ["geo_sample", group_column],
        observed=True
    ):

        row = {
            "stratification": stratification,
            "geo_sample": sample,
            "ucsc_sample": group["ucsc_sample"].iloc[0],
            "PCW": group["PCW"].iloc[0],
            "complexity_group": complexity_group,
            "n_cells": len(group),
            "median_library_size": median(group["library_size"]),
            "median_detected_genes": median(group["detected_genes"]),
            "median_endocrine_umi": median(group["endocrine_umi"]),
            "median_exocrine_umi": median(group["exocrine_umi"]),
            "pct_erythroid_supported": (
                group["erythroid_supported"].mean() * 100
            )
        }

        for threshold in THRESHOLDS:

            result = calculate_pattern(group, threshold)

            for pattern_name, mask in result.items():
                row[f"{pattern_name}_ge{threshold}_pct"] = (
                    mask.mean() * 100
                )

        tertile_rows.append(row)

tertile_by_sample = pd.DataFrame(tertile_rows)

tertile_by_sample.to_csv(
    OUT / "complexity_group_summary_by_sample.tsv",
    sep="\t",
    index=False
)

tertile_aggregate = (
    tertile_by_sample
    .groupby(["stratification", "complexity_group"])
    .agg(
        n_samples=("geo_sample", "nunique"),
        total_cells=("n_cells", "sum"),
        mean_both_ge5_pct=("both_ge5_pct", "mean"),
        median_both_ge5_pct=("both_ge5_pct", "median"),
        mean_both_ge10_pct=("both_ge10_pct", "mean"),
        median_both_ge10_pct=("both_ge10_pct", "median"),
        mean_endocrine_only_ge5_pct=("endocrine_only_ge5_pct", "mean"),
        mean_exocrine_only_ge5_pct=("exocrine_only_ge5_pct", "mean"),
        mean_neither_ge5_pct=("neither_ge5_pct", "mean"),
        mean_erythroid_supported_pct=("pct_erythroid_supported", "mean")
    )
    .reset_index()
)

tertile_aggregate.to_csv(
    OUT / "complexity_group_summary_across_samples.tsv",
    sep="\t",
    index=False
)

print("\nAcross-sample complexity-group summary:")
print(tertile_aggregate.to_string(index=False))


# ============================================================
# INDIVIDUAL GENE-PAIR ANALYSIS BY COMPLEXITY GROUP
# ============================================================

print("\n" + "=" * 75)
print("INDIVIDUAL GENE-PAIR EXPRESSION BY COMPLEXITY")
print("=" * 75)

pair_rows = []

for stratification in stratifications:

    group_column = f"{stratification}_complexity_group"

    for (sample, complexity_group), group in cells.groupby(
        ["geo_sample", group_column],
        observed=True
    ):

        for endocrine_gene, exocrine_gene in GENE_PAIRS:

            endocrine_counts = group[f"{endocrine_gene}_umi"]
            exocrine_counts = group[f"{exocrine_gene}_umi"]

            both_ge5 = (
                (endocrine_counts >= 5)
                & (exocrine_counts >= 5)
            )

            both_ge1 = (
                (endocrine_counts >= 1)
                & (exocrine_counts >= 1)
            )

            pair_rows.append({
                "stratification": stratification,
                "geo_sample": sample,
                "ucsc_sample": group["ucsc_sample"].iloc[0],
                "complexity_group": complexity_group,
                "endocrine_gene": endocrine_gene,
                "exocrine_gene": exocrine_gene,
                "n_cells": len(group),
                "n_both_ge1": int(both_ge1.sum()),
                "pct_both_ge1": both_ge1.mean() * 100,
                "n_both_ge5": int(both_ge5.sum()),
                "pct_both_ge5": both_ge5.mean() * 100
            })

pair_by_sample = pd.DataFrame(pair_rows)

pair_by_sample.to_csv(
    OUT / "gene_pair_expression_by_complexity_by_sample.tsv",
    sep="\t",
    index=False
)

pair_aggregate = (
    pair_by_sample
    .groupby(
        [
            "stratification",
            "complexity_group",
            "endocrine_gene",
            "exocrine_gene"
        ]
    )
    .agg(
        n_samples=("geo_sample", "nunique"),
        total_cells=("n_cells", "sum"),
        mean_sample_pct_both_ge5=("pct_both_ge5", "mean"),
        median_sample_pct_both_ge5=("pct_both_ge5", "median"),
        mean_sample_pct_both_ge1=("pct_both_ge1", "mean")
    )
    .reset_index()
)

pair_aggregate.to_csv(
    OUT / "gene_pair_expression_by_complexity_summary.tsv",
    sep="\t",
    index=False
)


# ============================================================
# SAMPLE-SPECIFIC SPEARMAN ASSOCIATIONS
# ============================================================

print("\n" + "=" * 75)
print("WITHIN-SAMPLE SPEARMAN ASSOCIATIONS")
print("=" * 75)

correlation_rows = []

for sample, group in cells.groupby("geo_sample"):

    for stratification, source_column in stratifications.items():

        for threshold in THRESHOLDS:

            correlation = group[
                [source_column, f"both_ge{threshold}"]
            ].corr(method="spearman").iloc[0, 1]

            correlation_rows.append({
                "geo_sample": sample,
                "ucsc_sample": group["ucsc_sample"].iloc[0],
                "stratification": stratification,
                "threshold_umi": threshold,
                "spearman_rho": correlation,
                "n_cells": len(group)
            })

correlation_summary = pd.DataFrame(correlation_rows)

correlation_summary.to_csv(
    OUT / "within_sample_complexity_expression_correlations.tsv",
    sep="\t",
    index=False
)

print(correlation_summary.to_string(index=False))


# ============================================================
# FIGURE 1: JOINT EXPRESSION ACROSS UMI DECILES
# ============================================================

fig, ax = plt.subplots(figsize=(9, 5.5))

umi_aggregate = decile_across_samples[
    decile_across_samples["stratification"] == "total_umi"
].sort_values("decile")

ax.plot(
    umi_aggregate["decile"],
    umi_aggregate["mean_sample_both_ge5_pct"],
    marker="o",
    label="Both modules >=5 UMIs"
)

ax.plot(
    umi_aggregate["decile"],
    umi_aggregate["mean_sample_both_ge10_pct"],
    marker="s",
    label="Both modules >=10 UMIs"
)

ax.set_xlabel("Within-sample total UMI decile (low to high)")
ax.set_ylabel("Mean sample-level erythroblasts (%)")
ax.set_title("Joint pancreatic expression across total UMI deciles")
ax.set_xticks(range(1, 11))
ax.set_ylim(bottom=0)
ax.grid(alpha=0.25)
ax.legend()

fig.tight_layout()
save_figure(fig, "figure_19_joint_expression_across_umi_deciles.png")


# ============================================================
# FIGURE 2: JOINT EXPRESSION ACROSS DETECTED-GENE DECILES
# ============================================================

fig, ax = plt.subplots(figsize=(9, 5.5))

gene_aggregate = decile_across_samples[
    decile_across_samples["stratification"] == "detected_genes"
].sort_values("decile")

ax.plot(
    gene_aggregate["decile"],
    gene_aggregate["mean_sample_both_ge5_pct"],
    marker="o",
    label="Both modules >=5 UMIs"
)

ax.plot(
    gene_aggregate["decile"],
    gene_aggregate["mean_sample_both_ge10_pct"],
    marker="s",
    label="Both modules >=10 UMIs"
)

ax.set_xlabel("Within-sample detected-gene decile (low to high)")
ax.set_ylabel("Mean sample-level erythroblasts (%)")
ax.set_title("Joint pancreatic expression across detected-gene deciles")
ax.set_xticks(range(1, 11))
ax.set_ylim(bottom=0)
ax.grid(alpha=0.25)
ax.legend()

fig.tight_layout()
save_figure(fig, "figure_20_joint_expression_across_gene_deciles.png")


# ============================================================
# FIGURE 3: GENE-PAIR EXPRESSION ACROSS COMPLEXITY GROUPS
# ============================================================

for stratification in stratifications:

    subset = pair_aggregate[
        pair_aggregate["stratification"] == stratification
    ]

    fig, axes = plt.subplots(
        1, 3, figsize=(16, 5),
        sharey=True
    )

    for ax, complexity_group in zip(axes, TERTILES):

        current = subset[
            subset["complexity_group"] == complexity_group
        ]

        matrix = current.pivot(
            index="endocrine_gene",
            columns="exocrine_gene",
            values="mean_sample_pct_both_ge5"
        )

        matrix = matrix.reindex(
            index=ENDOCRINE_GENES,
            columns=EXOCRINE_GENES
        )

        im = ax.imshow(
            matrix.values,
            aspect="auto",
            vmin=0
        )

        ax.set_title(complexity_group)

        ax.set_xticks(range(len(EXOCRINE_GENES)))
        ax.set_xticklabels(EXOCRINE_GENES)

        ax.set_yticks(range(len(ENDOCRINE_GENES)))
        ax.set_yticklabels(ENDOCRINE_GENES)

        ax.set_xlabel("Exocrine gene")

        for i in range(len(ENDOCRINE_GENES)):
            for j in range(len(EXOCRINE_GENES)):
                value = matrix.iloc[i, j]

                if pd.notna(value):
                    ax.text(
                        j, i, f"{value:.1f}",
                        ha="center", va="center",
                        fontsize=8
                    )

    axes[0].set_ylabel("Endocrine gene")

    fig.suptitle(
        f"Gene-pair co-expression across {stratification} complexity groups",
        y=1.02
    )

    fig.colorbar(
        im,
        ax=axes.tolist(),
        label="Mean sample-level co-expression (%)",
        shrink=0.8
    )

    fig.tight_layout()

    save_figure(
        fig,
        f"figure_21_gene_pair_expression_by_{stratification}.png"
    )


# ============================================================
# FIGURE 4: ERYTHROID SUPPORT ACROSS UMI DECILES
# ============================================================

fig, ax = plt.subplots(figsize=(9, 5.5))

erythroid_aggregate = (
    decile_summary[
        decile_summary["stratification"] == "total_umi"
    ]
    .groupby("decile")["pct_erythroid_supported"]
    .mean()
)

ax.plot(
    erythroid_aggregate.index,
    erythroid_aggregate.values,
    marker="o"
)

ax.set_xlabel("Within-sample total UMI decile (low to high)")
ax.set_ylabel("Mean sample-level erythroid-supported cells (%)")
ax.set_title("Erythroid support across total UMI deciles")
ax.set_xticks(range(1, 11))
ax.set_ylim(0, 105)
ax.grid(alpha=0.25)

fig.tight_layout()
save_figure(fig, "figure_22_erythroid_support_across_umi_deciles.png")


# ============================================================
# REPORT
# ============================================================

report = []

report.append("# Depth-Stratified Joint Pancreatic Expression in Erythroblasts")
report.append("")
report.append("## Objective")
report.append("")
report.append(
    "This analysis investigates whether joint endocrine-exocrine "
    "pancreatic transcript detection in erythroblasts remains evident "
    "across comparable cellular complexity ranges."
)
report.append("")
report.append("## Methods")
report.append("")
report.append(
    f"The analysis included {len(cells):,} erythroblasts from six "
    "GEO samples in GSE230403."
)
report.append("")
report.append(
    "Cells were assigned to ten within-sample deciles using total UMI "
    "counts and, separately, detected-gene counts. This means each "
    "sample was stratified independently rather than pooling cells "
    "from different samples before calculating deciles."
)
report.append("")
report.append(
    "For descriptive comparisons, deciles 1–3 were classified as low "
    "complexity, deciles 4–7 as intermediate complexity, and deciles "
    "8–10 as high complexity."
)
report.append("")
report.append(
    "Endocrine expression was defined using INS, GCG, SST and PPY. "
    "Exocrine expression was defined using CPA1, PRSS1, CTRB1 and AMY2A. "
    "Joint expression was assessed at module thresholds of at least "
    "5 and at least 10 UMIs."
)
report.append("")
report.append(
    "Sample-level percentages were calculated first. Across-sample "
    "summaries report the mean or median of those sample-level "
    "percentages, giving each sample equal weight in the summary."
)
report.append("")
report.append("## Joint expression across total UMI deciles")
report.append("")
report.append(
    markdown_table(
        umi_aggregate[
            [
                "decile", "n_samples", "total_cells",
                "mean_sample_both_ge5_pct",
                "mean_sample_both_ge10_pct"
            ]
        ]
    )
)
report.append("")
report.append("## Joint expression across detected-gene deciles")
report.append("")
report.append(
    markdown_table(
        gene_aggregate[
            [
                "decile", "n_samples", "total_cells",
                "mean_sample_both_ge5_pct",
                "mean_sample_both_ge10_pct"
            ]
        ]
    )
)
report.append("")
report.append("## Complexity-group summaries")
report.append("")
report.append(markdown_table(tertile_aggregate))
report.append("")
report.append("## Gene-pair expression across complexity groups")
report.append("")
report.append(
    "The table below reports the mean sample-level percentage of "
    "erythroblasts with at least 5 UMIs for both genes."
)
report.append("")
report.append(
    markdown_table(
        pair_aggregate[
            [
                "stratification", "complexity_group",
                "endocrine_gene", "exocrine_gene",
                "n_samples", "mean_sample_pct_both_ge5"
            ]
        ]
    )
)
report.append("")
report.append("## Within-sample associations")
report.append("")
report.append(
    markdown_table(correlation_summary)
)
report.append("")
report.append("## Sample-specific complexity-group results")
report.append("")
report.append(markdown_table(tertile_by_sample))
report.append("")
report.append("## Interpretation and limitations")
report.append("")
report.append(
    "- Within-sample deciles reduce confounding from differences in "
    "sequencing depth between GEO samples, but they do not remove all "
    "technical or biological differences."
)
report.append(
    "- Total UMI count is not fully independent of pancreatic UMI counts "
    "because pancreatic transcripts contribute to total UMI count."
)
report.append(
    "- Detected-gene count provides a complementary measure of library "
    "complexity, but it is also influenced by sequencing depth and "
    "transcript abundance."
)
report.append(
    "- Deciles contain relatively small numbers of cells within each "
    "sample. Sample-level consistency is therefore important when "
    "interpreting the results."
)
report.append(
    "- The mean across samples gives each sample equal weight. It is "
    "not the same as pooling all cells and calculating one overall "
    "percentage."
)
report.append(
    "- Gene-pair co-detection does not prove coordinated biological "
    "expression, contamination or multiplets."
)
report.append(
    "- The six samples are the relevant sample-level units. Individual "
    "cells and deciles must not be treated as independent biological "
    "replicates."
)
report.append("")
report.append("## Figures")
report.append("")
report.append(
    "19. Joint expression across within-sample total UMI deciles."
)
report.append(
    "20. Joint expression across within-sample detected-gene deciles."
)
report.append(
    "21. Individual endocrine-exocrine gene-pair expression across "
    "low, intermediate and high complexity groups."
)
report.append(
    "22. Erythroid support across total UMI deciles."
)
report.append("")
report.append("## Output directories")
report.append("")
report.append(f"Results: `{OUT}`")
report.append("")
report.append(f"Figures: `{FIG}`")
report.append("")
report.append("## Overall conclusion")
report.append("")
report.append(
    "This analysis describes how joint pancreatic transcript detection "
    "varies across within-sample cellular complexity ranges. Persistence "
    "of a signal in lower-complexity cells would show that the pattern is "
    "not restricted to the highest-complexity group, but would not by "
    "itself establish its biological origin. The results must be "
    "interpreted alongside sample consistency, gene-level patterns and "
    "the limitations of the available data."
)

DOC.write_text("\n".join(report) + "\n")

# ============================================================
# COMPLETION SUMMARY
# ============================================================

print("\n" + "=" * 75)
print("SCRIPT 21 COMPLETED")
print("=" * 75)

print(f"\nErythroblasts analysed: {len(cells):,}")
print(f"Samples: {cells['geo_sample'].nunique()}")

print(f"\nResults directory: {OUT}")
print(f"Figures directory: {FIG}")
print(f"Report: {DOC}")

print("\nGenerated result files:")
for path in sorted(OUT.glob("*")):
    print(f"  {path.name}")

print("\nGenerated figures:")
for path in sorted(FIG.glob("figure_*.png")):
    print(f"  {path.name}")
