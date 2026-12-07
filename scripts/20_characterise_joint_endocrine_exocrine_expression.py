#!/usr/bin/env python3

"""
Characterise joint endocrine and exocrine pancreatic gene expression
within erythroblasts in GSE230403.

The analysis examines:
1. Endocrine and exocrine module expression within individual erythroblasts.
2. Co-expression of individual endocrine-exocrine gene pairs.
3. Expression patterns across the six GEO samples.
4. Relationships between pancreatic signals, erythroid support and
   cell-library complexity.

Module thresholds are based on summed raw UMI counts:
    >= 5 UMIs
    >= 10 UMIs

These thresholds describe transcript detection patterns. They do not
establish cell identity, contamination, multiplets or biological
expression.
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

OUT = Path("results/pancreatic_signal_diagnostics/joint_expression")
FIG = Path("figures/pancreatic_signal_diagnostics/joint_expression")
DOC = Path("docs/16_gse230403_joint_endocrine_exocrine_expression.md")

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
DOC.parent.mkdir(parents=True, exist_ok=True)

ENDOCRINE_GENES = ["INS", "GCG", "SST", "PPY"]
EXOCRINE_GENES = ["CPA1", "PRSS1", "CTRB1", "AMY2A"]

ERYTHROID_GENES = [
    "HBA1", "HBA2", "HBB", "HBG1", "HBG2",
    "GYPA", "GYPB", "ALAS2", "AHSP", "KLF1",
    "SLC4A1", "TFRC", "EPOR", "BPGM", "CA1"
]

THRESHOLDS = [5, 10]


# ============================================================
# HELPER FUNCTIONS
# ============================================================

def markdown_table(df, max_rows=100):
    """Convert a DataFrame to Markdown without requiring tabulate."""

    if df.empty:
        return "_No rows available._"

    display = df.head(max_rows).copy()
    display = display.replace({np.nan: "NA"})

    columns = [str(c) for c in display.columns]

    def clean(value):
        if isinstance(value, (float, np.floating)):
            if not np.isfinite(value):
                return "NA"
            return f"{value:.3f}"
        return str(value).replace("|", "\\|").replace("\n", " ")

    rows = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |"
    ]

    for _, row in display.iterrows():
        rows.append(
            "| " + " | ".join(clean(row[c]) for c in display.columns) + " |"
        )

    if len(df) > max_rows:
        rows.append(f"\n_Showing {max_rows} of {len(df)} rows._")

    return "\n".join(rows)


def safe_median(series):
    values = pd.to_numeric(series, errors="coerce").dropna()
    return values.median() if len(values) else np.nan


def safe_mean(series):
    values = pd.to_numeric(series, errors="coerce").dropna()
    return values.mean() if len(values) else np.nan


def save_figure(fig, filename):
    fig.savefig(FIG / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved figure: {FIG / filename}")


# ============================================================
# LOAD DATA
# ============================================================

print("\n" + "=" * 75)
print("SCRIPT 20: JOINT ENDOCRINE-EXOCRINE EXPRESSION")
print("=" * 75)

print("\nLoading cell-level metrics...")

df = pd.read_csv(INPUT, sep="\t", low_memory=False)

required = (
    ["Celltype", "geo_sample", "ucsc_sample",
     "total_umi_matrix", "nFeature_RNA"]
    + [f"{g}_umi" for g in ENDOCRINE_GENES + EXOCRINE_GENES]
    + [f"{g}_umi" for g in ERYTHROID_GENES]
)

missing = [col for col in required if col not in df.columns]

if missing:
    raise ValueError(
        "Required columns are missing from the input table:\n"
        + "\n".join(missing)
    )

print(f"Loaded {len(df):,} cells.")
print(f"Available columns: {len(df.columns)}")


# ============================================================
# SELECT ERYTHROBLASTS
# ============================================================

erythroblasts = df[
    df["Celltype"].astype("string").str.contains(
        "erythroblast", case=False, na=False
    )
].copy()

if erythroblasts.empty:
    raise ValueError("No erythroblasts found using the Celltype column.")

print(f"\nErythroblasts identified: {len(erythroblasts):,}")

# Convert relevant columns to numeric values.
numeric_columns = (
    [f"{g}_umi" for g in ENDOCRINE_GENES + EXOCRINE_GENES + ERYTHROID_GENES]
    + ["total_umi_matrix", "nCount_RNA", "nFeature_RNA"]
)

for col in numeric_columns:
    if col in erythroblasts.columns:
        erythroblasts[col] = pd.to_numeric(
            erythroblasts[col], errors="coerce"
        ).fillna(0)

# Use the matrix UMI total as the primary library-size measurement.
# Fall back to nCount_RNA only where the matrix total is unavailable or zero.
if "total_umi_matrix" in erythroblasts.columns:
    erythroblasts["library_size"] = erythroblasts["total_umi_matrix"]

    if "nCount_RNA" in erythroblasts.columns:
        fallback = erythroblasts["library_size"] <= 0
        erythroblasts.loc[fallback, "library_size"] = (
            erythroblasts.loc[fallback, "nCount_RNA"]
        )
else:
    erythroblasts["library_size"] = erythroblasts["nCount_RNA"]

erythroblasts["detected_genes"] = erythroblasts["nFeature_RNA"]

# Recalculate module totals directly from individual gene columns.
erythroblasts["endocrine_umi_recalculated"] = erythroblasts[
    [f"{g}_umi" for g in ENDOCRINE_GENES]
].sum(axis=1)

erythroblasts["exocrine_umi_recalculated"] = erythroblasts[
    [f"{g}_umi" for g in EXOCRINE_GENES]
].sum(axis=1)

erythroblasts["erythroid_umi_recalculated"] = erythroblasts[
    [f"{g}_umi" for g in ERYTHROID_GENES]
].sum(axis=1)

erythroblasts["endocrine_genes_detected_recalculated"] = (
    erythroblasts[[f"{g}_umi" for g in ENDOCRINE_GENES]] > 0
).sum(axis=1)

erythroblasts["exocrine_genes_detected_recalculated"] = (
    erythroblasts[[f"{g}_umi" for g in EXOCRINE_GENES]] > 0
).sum(axis=1)

erythroblasts["erythroid_genes_detected_recalculated"] = (
    erythroblasts[[f"{g}_umi" for g in ERYTHROID_GENES]] > 0
).sum(axis=1)

# Recalculate erythroid support using the same definition used previously.
erythroblasts["erythroid_supported_recalculated"] = (
    (erythroblasts["erythroid_umi_recalculated"] >= 5)
    & (erythroblasts["erythroid_genes_detected_recalculated"] >= 3)
)

# Normalised module expression per 10,000 total UMIs.
denominator = erythroblasts["library_size"].replace(0, np.nan)

erythroblasts["endocrine_per_10k"] = (
    erythroblasts["endocrine_umi_recalculated"] / denominator * 10000
)

erythroblasts["exocrine_per_10k"] = (
    erythroblasts["exocrine_umi_recalculated"] / denominator * 10000
)

erythroblasts["erythroid_per_10k"] = (
    erythroblasts["erythroid_umi_recalculated"] / denominator * 10000
)


# ============================================================
# MODULE EXPRESSION PATTERNS
# ============================================================

print("\n" + "=" * 75)
print("MODULE EXPRESSION PATTERNS")
print("=" * 75)

pattern_tables = []

for threshold in THRESHOLDS:

    endocrine_positive = (
        erythroblasts["endocrine_umi_recalculated"] >= threshold
    )

    exocrine_positive = (
        erythroblasts["exocrine_umi_recalculated"] >= threshold
    )

    conditions = [
        endocrine_positive & exocrine_positive,
        endocrine_positive & ~exocrine_positive,
        ~endocrine_positive & exocrine_positive,
        ~endocrine_positive & ~exocrine_positive
    ]

    labels = [
        "Both endocrine and exocrine",
        "Endocrine only",
        "Exocrine only",
        "Neither"
    ]

    erythroblasts[f"pattern_ge{threshold}"] = np.select(
        conditions,
        labels,
        default="Unclassified"
    )

    counts = (
        erythroblasts[f"pattern_ge{threshold}"]
        .value_counts()
        .reindex(labels, fill_value=0)
    )

    for label in labels:
        n = int(counts[label])

        pattern_tables.append({
            "threshold_umi": threshold,
            "expression_pattern": label,
            "n_cells": n,
            "pct_erythroblasts": n / len(erythroblasts) * 100
        })

    print(f"\nModule threshold: >= {threshold} UMIs")

    for label in labels:
        n = int(counts[label])
        pct = n / len(erythroblasts) * 100
        print(f"{label:35s} {n:5d} cells ({pct:6.2f}%)")


pattern_summary = pd.DataFrame(pattern_tables)

pattern_summary.to_csv(
    OUT / "module_expression_patterns.tsv",
    sep="\t",
    index=False
)


# ============================================================
# CELL-LEVEL METRICS
# ============================================================

cell_output_columns = [
    "cell_id", "geo_sample", "ucsc_sample", "PCW", "Celltype",
    "library_size", "detected_genes",
    "endocrine_umi_recalculated",
    "exocrine_umi_recalculated",
    "erythroid_umi_recalculated",
    "endocrine_genes_detected_recalculated",
    "exocrine_genes_detected_recalculated",
    "erythroid_genes_detected_recalculated",
    "erythroid_supported_recalculated",
    "endocrine_per_10k", "exocrine_per_10k", "erythroid_per_10k",
    "pattern_ge5", "pattern_ge10"
]

for gene in ENDOCRINE_GENES + EXOCRINE_GENES:
    cell_output_columns.append(f"{gene}_umi")

for col in cell_output_columns:
    if col not in erythroblasts.columns:
        erythroblasts[col] = np.nan

erythroblasts[cell_output_columns].to_csv(
    OUT / "erythroblast_joint_expression_cell_metrics.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip"
)


# ============================================================
# INDIVIDUAL ENDOCRINE-EXOCRINE GENE PAIRS
# ============================================================

print("\n" + "=" * 75)
print("INDIVIDUAL GENE-PAIR CO-EXPRESSION")
print("=" * 75)

pairwise_rows = []

for endocrine_gene in ENDOCRINE_GENES:
    for exocrine_gene in EXOCRINE_GENES:

        endocrine_counts = erythroblasts[f"{endocrine_gene}_umi"]
        exocrine_counts = erythroblasts[f"{exocrine_gene}_umi"]

        row = {
            "endocrine_gene": endocrine_gene,
            "exocrine_gene": exocrine_gene
        }

        for threshold in [1, 5]:

            endocrine_detected = endocrine_counts >= threshold
            exocrine_detected = exocrine_counts >= threshold

            both = endocrine_detected & exocrine_detected

            row[f"n_both_ge{threshold}"] = int(both.sum())
            row[f"pct_both_ge{threshold}"] = (
                both.mean() * 100
            )

            row[f"pct_endocrine_positive_ge{threshold}"] = (
                endocrine_detected.mean() * 100
            )

            row[f"pct_exocrine_positive_ge{threshold}"] = (
                exocrine_detected.mean() * 100
            )

        pairwise_rows.append(row)

pairwise_summary = pd.DataFrame(pairwise_rows)

pairwise_summary = pairwise_summary.sort_values(
    "pct_both_ge5", ascending=False
)

pairwise_summary.to_csv(
    OUT / "endocrine_exocrine_gene_pair_coexpression.tsv",
    sep="\t",
    index=False
)

print(
    pairwise_summary[
        [
            "endocrine_gene", "exocrine_gene",
            "n_both_ge5", "pct_both_ge5"
        ]
    ].to_string(index=False)
)


# ============================================================
# SAMPLE-LEVEL EXPRESSION PATTERNS
# ============================================================

print("\n" + "=" * 75)
print("SAMPLE-LEVEL EXPRESSION PATTERNS")
print("=" * 75)

sample_column = "geo_sample"

sample_rows = []

for sample, group in erythroblasts.groupby(
    sample_column, dropna=False
):

    row = {
        "geo_sample": sample,
        "ucsc_sample": group["ucsc_sample"].iloc[0],
        "PCW": group["PCW"].iloc[0],
        "n_erythroblasts": len(group)
    }

    for threshold in THRESHOLDS:

        pattern_col = f"pattern_ge{threshold}"

        for pattern in [
            "Both endocrine and exocrine",
            "Endocrine only",
            "Exocrine only",
            "Neither"
        ]:

            n = (group[pattern_col] == pattern).sum()

            safe_name = (
                pattern.lower()
                .replace(" ", "_")
                .replace("-", "_")
            )

            row[f"{safe_name}_ge{threshold}_n"] = int(n)

            row[f"{safe_name}_ge{threshold}_pct"] = (
                n / len(group) * 100 if len(group) else np.nan
            )

    row["median_library_size"] = safe_median(group["library_size"])
    row["median_detected_genes"] = safe_median(group["detected_genes"])
    row["median_endocrine_umi"] = safe_median(
        group["endocrine_umi_recalculated"]
    )
    row["median_exocrine_umi"] = safe_median(
        group["exocrine_umi_recalculated"]
    )

    sample_rows.append(row)

sample_summary = pd.DataFrame(sample_rows).sort_values("geo_sample")

sample_summary.to_csv(
    OUT / "joint_expression_patterns_by_sample.tsv",
    sep="\t",
    index=False
)

print(
    sample_summary[
        [
            "geo_sample", "ucsc_sample", "PCW", "n_erythroblasts",
            "both_endocrine_and_exocrine_ge5_pct",
            "both_endocrine_and_exocrine_ge10_pct",
            "endocrine_only_ge5_pct",
            "exocrine_only_ge5_pct"
        ]
    ].to_string(index=False)
)


# ============================================================
# EXPRESSION PATTERNS AND CELL COMPLEXITY
# ============================================================

print("\n" + "=" * 75)
print("CELL COMPLEXITY BY EXPRESSION PATTERN")
print("=" * 75)

complexity_rows = []

for threshold in THRESHOLDS:

    pattern_col = f"pattern_ge{threshold}"

    for pattern, group in erythroblasts.groupby(pattern_col):

        complexity_rows.append({
            "threshold_umi": threshold,
            "expression_pattern": pattern,
            "n_cells": len(group),
            "median_library_size": safe_median(group["library_size"]),
            "mean_library_size": safe_mean(group["library_size"]),
            "median_detected_genes": safe_median(group["detected_genes"]),
            "median_endocrine_umi": safe_median(
                group["endocrine_umi_recalculated"]
            ),
            "median_exocrine_umi": safe_median(
                group["exocrine_umi_recalculated"]
            ),
            "median_erythroid_umi": safe_median(
                group["erythroid_umi_recalculated"]
            ),
            "pct_erythroid_supported": (
                group["erythroid_supported_recalculated"].mean() * 100
            )
        })

complexity_summary = pd.DataFrame(complexity_rows)

complexity_summary.to_csv(
    OUT / "cell_complexity_by_expression_pattern.tsv",
    sep="\t",
    index=False
)

print(complexity_summary.to_string(index=False))


# ============================================================
# INDIVIDUAL GENE EXPRESSION WITHIN PATTERN GROUPS
# ============================================================

gene_pattern_rows = []

for threshold in THRESHOLDS:

    pattern_col = f"pattern_ge{threshold}"

    for pattern, group in erythroblasts.groupby(pattern_col):

        for gene in ENDOCRINE_GENES + EXOCRINE_GENES:

            counts = group[f"{gene}_umi"]

            gene_pattern_rows.append({
                "threshold_umi": threshold,
                "expression_pattern": pattern,
                "gene": gene,
                "n_cells": len(group),
                "pct_gene_positive": (counts > 0).mean() * 100,
                "pct_gene_ge5": (counts >= 5).mean() * 100,
                "median_gene_umi": safe_median(counts),
                "mean_gene_umi": safe_mean(counts)
            })

gene_pattern_summary = pd.DataFrame(gene_pattern_rows)

gene_pattern_summary.to_csv(
    OUT / "individual_gene_expression_by_pattern.tsv",
    sep="\t",
    index=False
)


# ============================================================
# FIGURE 1: MODULE EXPRESSION PATTERNS
# ============================================================

pattern_order = [
    "Both endocrine and exocrine",
    "Endocrine only",
    "Exocrine only",
    "Neither"
]

fig, ax = plt.subplots(figsize=(10, 6))

x = np.arange(len(pattern_order))
width = 0.36

for i, threshold in enumerate(THRESHOLDS):

    values = (
        pattern_summary[
            pattern_summary["threshold_umi"] == threshold
        ]
        .set_index("expression_pattern")
        .reindex(pattern_order)["pct_erythroblasts"]
        .fillna(0)
    )

    positions = x + (i - 0.5) * width

    bars = ax.bar(
        positions,
        values,
        width,
        label=f">= {threshold} UMIs"
    )

    ax.bar_label(
        bars,
        labels=[f"{v:.1f}%" for v in values],
        padding=3,
        fontsize=8
    )

ax.set_xticks(x)
ax.set_xticklabels(pattern_order, rotation=15, ha="right")
ax.set_ylabel("Erythroblasts (%)")
ax.set_title("Joint endocrine and exocrine expression patterns")
ax.legend(title="Module threshold")
ax.set_ylim(0, 100)
ax.grid(axis="y", alpha=0.25)

fig.tight_layout()
save_figure(fig, "figure_15_joint_module_expression_patterns.png")


# ============================================================
# FIGURE 2: INDIVIDUAL GENE-PAIR CO-EXPRESSION
# ============================================================

matrix = pairwise_summary.pivot(
    index="endocrine_gene",
    columns="exocrine_gene",
    values="pct_both_ge5"
)

matrix = matrix.reindex(
    index=ENDOCRINE_GENES,
    columns=EXOCRINE_GENES
)

fig, ax = plt.subplots(figsize=(8, 5.5))

image = ax.imshow(matrix.values, aspect="auto")

ax.set_xticks(np.arange(len(EXOCRINE_GENES)))
ax.set_xticklabels(EXOCRINE_GENES)

ax.set_yticks(np.arange(len(ENDOCRINE_GENES)))
ax.set_yticklabels(ENDOCRINE_GENES)

ax.set_xlabel("Exocrine genes")
ax.set_ylabel("Endocrine genes")
ax.set_title("Gene-pair co-expression in erythroblasts (>=5 UMIs)")

for i in range(len(ENDOCRINE_GENES)):
    for j in range(len(EXOCRINE_GENES)):
        value = matrix.iloc[i, j]

        ax.text(
            j, i, f"{value:.1f}%",
            ha="center", va="center",
            fontsize=9
        )

fig.colorbar(image, ax=ax, label="Erythroblasts co-expressing both genes (%)")

fig.tight_layout()
save_figure(fig, "figure_16_endocrine_exocrine_gene_pair_heatmap.png")


# ============================================================
# FIGURE 3: SAMPLE-LEVEL BOTH-MODULE EXPRESSION
# ============================================================

fig, ax = plt.subplots(figsize=(9, 5.5))

x = np.arange(len(sample_summary))
width = 0.36

for i, threshold in enumerate(THRESHOLDS):

    col = f"both_endocrine_and_exocrine_ge{threshold}_pct"

    values = sample_summary[col].fillna(0)

    positions = x + (i - 0.5) * width

    bars = ax.bar(
        positions,
        values,
        width,
        label=f">= {threshold} UMIs"
    )

    ax.bar_label(
        bars,
        labels=[f"{v:.1f}" for v in values],
        padding=2,
        fontsize=8
    )

ax.set_xticks(x)
ax.set_xticklabels(sample_summary["ucsc_sample"])

ax.set_xlabel("UCSC sample")
ax.set_ylabel("Erythroblasts expressing both modules (%)")
ax.set_title("Joint endocrine-exocrine expression across samples")
ax.legend(title="Module threshold")
ax.grid(axis="y", alpha=0.25)

fig.tight_layout()
save_figure(fig, "figure_17_joint_expression_across_samples.png")


# ============================================================
# FIGURE 4: CELL-LEVEL ENDOCRINE VS EXOCRINE SIGNAL
# ============================================================

fig, ax = plt.subplots(figsize=(8, 6))

supported = erythroblasts["erythroid_supported_recalculated"]

ax.scatter(
    erythroblasts.loc[~supported, "endocrine_per_10k"],
    erythroblasts.loc[~supported, "exocrine_per_10k"],
    alpha=0.55,
    s=22,
    label="Not erythroid-supported"
)

ax.scatter(
    erythroblasts.loc[supported, "endocrine_per_10k"],
    erythroblasts.loc[supported, "exocrine_per_10k"],
    alpha=0.55,
    s=22,
    label="Erythroid-supported"
)

ax.set_xlabel("Endocrine module UMIs per 10,000 total UMIs")
ax.set_ylabel("Exocrine module UMIs per 10,000 total UMIs")
ax.set_title("Endocrine and exocrine signal within individual erythroblasts")
ax.legend()
ax.grid(alpha=0.2)

fig.tight_layout()
save_figure(fig, "figure_18_endocrine_vs_exocrine_cell_expression.png")


# ============================================================
# REPORT
# ============================================================

n_cells = len(erythroblasts)

report = []

report.append("# Joint Endocrine–Exocrine Expression in Erythroblasts")
report.append("")
report.append("## Objective")
report.append("")
report.append(
    "This analysis investigates whether endocrine and exocrine "
    "pancreatic-associated transcripts occur together within individual "
    "erythroblasts in the GSE230403 fetal pancreas single-nucleus dataset."
)
report.append("")
report.append(
    "The analysis examines module-level expression patterns, individual "
    "gene-pair co-expression, sample consistency and cell-library complexity."
)
report.append("")
report.append("## Methods")
report.append("")
report.append(
    f"The analysis included {n_cells:,} cells annotated as erythroblasts. "
    "Endocrine expression was calculated from INS, GCG, SST and PPY. "
    "Exocrine expression was calculated from CPA1, PRSS1, CTRB1 and AMY2A."
)
report.append("")
report.append(
    "Module expression was defined as the sum of raw UMI counts across "
    "the genes in each module. Expression patterns were classified using "
    "thresholds of at least 5 and at least 10 module UMIs."
)
report.append("")
report.append(
    "Erythroid support was recalculated as at least 5 UMIs across the "
    "15-gene erythroid panel and detection of at least 3 erythroid genes."
)
report.append("")
report.append(
    "Normalised module expression was calculated as module UMIs divided "
    "by total cell UMIs and multiplied by 10,000."
)
report.append("")
report.append("## Module expression patterns")
report.append("")
report.append(markdown_table(pattern_summary))
report.append("")
report.append("## Individual endocrine-exocrine gene pairs")
report.append("")
report.append(
    "The following table reports the percentage of erythroblasts with "
    "at least 5 UMIs for both genes in each pair."
)
report.append("")
report.append(
    markdown_table(
        pairwise_summary[
            [
                "endocrine_gene", "exocrine_gene",
                "n_both_ge5", "pct_both_ge5"
            ]
        ]
    )
)
report.append("")
report.append("## Sample-level patterns")
report.append("")
report.append(
    markdown_table(
        sample_summary[
            [
                "geo_sample", "ucsc_sample", "PCW", "n_erythroblasts",
                "both_endocrine_and_exocrine_ge5_pct",
                "both_endocrine_and_exocrine_ge10_pct",
                "endocrine_only_ge5_pct",
                "exocrine_only_ge5_pct"
            ]
        ]
    )
)
report.append("")
report.append("## Cell complexity")
report.append("")
report.append(
    markdown_table(complexity_summary)
)
report.append("")
report.append("## Interpretation considerations")
report.append("")
report.append(
    "- Co-detection of endocrine and exocrine transcripts does not establish "
    "that erythroblasts genuinely express pancreatic differentiation programmes."
)
report.append(
    "- A cell with transcripts from both modules may reflect biological "
    "expression, ambient RNA, technical effects, cell multiplets, or a "
    "combination of factors."
)
report.append(
    "- Higher library complexity can increase the probability of detecting "
    "multiple genes. The complexity summaries should therefore be considered "
    "when interpreting co-expression."
)
report.append(
    "- The six GEO samples provide the relevant sample-level context. "
    "Individual cells and gene pairs are not independent biological replicates."
)
report.append(
    "- The other cell types in the dataset are heterogeneous, so this analysis "
    "does not identify the source of any unexpected transcripts."
)
report.append("")
report.append("## Figures")
report.append("")
report.append(
    "1. `figure_15_joint_module_expression_patterns.png` – module expression "
    "patterns at two thresholds."
)
report.append(
    "2. `figure_16_endocrine_exocrine_gene_pair_heatmap.png` – individual "
    "endocrine-exocrine gene-pair co-expression."
)
report.append(
    "3. `figure_17_joint_expression_across_samples.png` – sample-level "
    "frequency of cells expressing both modules."
)
report.append(
    "4. `figure_18_endocrine_vs_exocrine_cell_expression.png` – normalised "
    "module expression within individual erythroblasts, stratified by "
    "erythroid support."
)
report.append("")
report.append("## Output files")
report.append("")
report.append(f"Results directory: `{OUT}`")
report.append("")
report.append(f"Figures directory: `{FIG}`")
report.append("")
report.append("## Overall conclusion")
report.append("")
report.append(
    "The results should be interpreted as a characterisation of transcript "
    "co-detection in cells annotated as erythroblasts. They are not, by "
    "themselves, evidence of cell contamination, multiplets, or genuine "
    "pancreatic gene expression by erythroblasts. These possibilities require "
    "additional evidence."
)

DOC.write_text("\n".join(report) + "\n")

print("\n" + "=" * 75)
print("SCRIPT 20 COMPLETED")
print("=" * 75)

print(f"\nResults: {OUT}")
print(f"Figures: {FIG}")
print(f"Report:  {DOC}")

print("\nGenerated tables:")
for path in sorted(OUT.glob("*")):
    print(f"  {path.name}")

print("\nGenerated figures:")
for path in sorted(FIG.glob("figure_1[5-8]*")):
    print(f"  {path.name}")
