#!/usr/bin/env python3

"""
Script 22
Characterise high-complexity erythroblasts with joint endocrine-exocrine
pancreatic expression.

High complexity is defined within each GEO sample as being in the top
10% for BOTH nCount_RNA and nFeature_RNA.

Candidate cells must additionally have:
    endocrine_umi >= 5
    exocrine_umi >= 5

This is a descriptive diagnostic analysis. It does not classify cells
as doublets, contaminants, or genuine pancreatic-erythroid hybrids.
"""

from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


# ---------------------------------------------------------------------
# PATHS AND SETTINGS
# ---------------------------------------------------------------------

ROOT = Path(".")
INPUT = (
    ROOT
    / "results/pancreatic_signal_diagnostics/"
    / "joint_erythroid_pancreatic_cell_metrics.tsv.gz"
)

OUT = ROOT / "results/pancreatic_signal_diagnostics/high_complexity"
FIG = ROOT / "figures/pancreatic_signal_diagnostics/high_complexity"
DOC = ROOT / "docs/18_gse230403_high_complexity_erythroblast_characterisation.md"

OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
DOC.parent.mkdir(parents=True, exist_ok=True)

sns.set_theme(style="whitegrid", context="talk")
warnings.filterwarnings("ignore", category=RuntimeWarning)

ENDOCRINE_GENES = ["INS", "GCG", "SST", "PPY"]
EXOCRINE_GENES = ["CPA1", "PRSS1", "CTRB1", "AMY2A"]

ERYTHROID_GENES = [
    "HBA1", "HBA2", "HBB", "HBG1", "HBG2",
    "GYPA", "GYPB", "ALAS2", "AHSP", "KLF1",
    "SLC4A1", "TFRC", "EPOR", "BPGM", "CA1"
]

PANCREATIC_GENES = ENDOCRINE_GENES + EXOCRINE_GENES
PROFILE_GENES = ERYTHROID_GENES + PANCREATIC_GENES

REQUIRED = [
    "cell_id", "geo_sample", "ucsc_sample", "Celltype",
    "nCount_RNA", "nFeature_RNA",
    "endocrine_umi", "exocrine_umi",
    "erythroid_umi", "erythroid_genes_detected",
    "erythroid_supported"
]


# ---------------------------------------------------------------------
# HELPERS
# ---------------------------------------------------------------------

def save_figure(fig, filename):
    path = FIG / filename
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved figure: {path}")


def markdown_table(df, max_rows=30):
    """Create Markdown tables without requiring the tabulate package."""
    if df.empty:
        return "_No rows available._"

    display = df.head(max_rows).copy()
    columns = list(display.columns)

    def fmt(value):
        if pd.isna(value):
            return ""
        if isinstance(value, (float, np.floating)):
            return f"{value:.3f}"
        return str(value).replace("|", "\\|")

    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join(["---"] * len(columns)) + " |"
    ]

    for _, row in display.iterrows():
        lines.append("| " + " | ".join(fmt(row[c]) for c in columns) + " |")

    return "\n".join(lines)


def safe_median(series):
    return float(series.median()) if len(series) else np.nan


# ---------------------------------------------------------------------
# LOAD AND VALIDATE
# ---------------------------------------------------------------------

print("=" * 75)
print("SCRIPT 22: HIGH-COMPLEXITY ERYTHROBLAST CHARACTERISATION")
print("=" * 75)

if not INPUT.exists():
    raise FileNotFoundError(
        f"Input file not found: {INPUT}\n"
        "Check that Script 20 completed and produced its cell-level table."
    )

df = pd.read_csv(INPUT, sep="\\t", compression="gzip")
print(f"Loaded {len(df):,} cells.")

# Map Script 20 output columns to the names expected by Script 22.
COLUMN_RENAME = {
    "library_size": "nCount_RNA",
    "detected_genes": "nFeature_RNA",
    "endocrine_umi_recalculated": "endocrine_umi",
    "exocrine_umi_recalculated": "exocrine_umi",
    "erythroid_umi_recalculated": "erythroid_umi",
    "erythroid_genes_detected_recalculated": "erythroid_genes_detected",
    "erythroid_supported_recalculated": "erythroid_supported",
}

df.rename(columns=COLUMN_RENAME, inplace=True)
print("Input columns harmonised.")

missing = [c for c in REQUIRED if c not in df.columns]
if missing:
    raise ValueError(f"Required columns missing from input: {missing}")

# Keep erythroblasts only.
ery = df[
    df["Celltype"].astype(str).str.contains(
        "erythroblast", case=False, na=False
    )
].copy()

print(f"Erythroblasts identified: {len(ery):,}")

if ery.empty:
    raise ValueError("No erythroblasts were identified.")

# Ensure numeric columns are numeric.
numeric_cols = [
    "nCount_RNA", "nFeature_RNA", "endocrine_umi",
    "exocrine_umi", "erythroid_umi",
    "erythroid_genes_detected"
] + [f"{g}_umi" for g in PROFILE_GENES]

for col in numeric_cols:
    if col in ery.columns:
        ery[col] = pd.to_numeric(ery[col], errors="coerce").fillna(0)

# Check individual gene columns.
missing_genes = [f"{g}_umi" for g in PROFILE_GENES if f"{g}_umi" not in ery.columns]
if missing_genes:
    raise ValueError(f"Gene-level columns missing: {missing_genes}")


# ---------------------------------------------------------------------
# WITHIN-SAMPLE COMPLEXITY RANKS
# ---------------------------------------------------------------------

print("\nAssigning within-sample complexity percentiles...")

ery["umi_complexity_percentile"] = (
    ery.groupby("geo_sample")["nCount_RNA"]
    .rank(method="average", pct=True)
)

ery["gene_complexity_percentile"] = (
    ery.groupby("geo_sample")["nFeature_RNA"]
    .rank(method="average", pct=True)
)

ery["top_decile_umi"] = ery["umi_complexity_percentile"] >= 0.90
ery["top_decile_genes"] = ery["gene_complexity_percentile"] >= 0.90

ery["high_complexity_both"] = (
    ery["top_decile_umi"] & ery["top_decile_genes"]
)

ery["joint_endocrine_exocrine_ge5"] = (
    (ery["endocrine_umi"] >= 5) &
    (ery["exocrine_umi"] >= 5)
)

ery["joint_endocrine_exocrine_ge10"] = (
    (ery["endocrine_umi"] >= 10) &
    (ery["exocrine_umi"] >= 10)
)

ery["candidate_high_complexity_joint"] = (
    ery["high_complexity_both"] &
    ery["joint_endocrine_exocrine_ge5"]
)

ery["candidate_high_complexity_joint_ge10"] = (
    ery["high_complexity_both"] &
    ery["joint_endocrine_exocrine_ge10"]
)

ery["expression_group"] = np.select(
    [
        ery["candidate_high_complexity_joint"],
        ery["high_complexity_both"],
        ery["joint_endocrine_exocrine_ge5"]
    ],
    [
        "High complexity + joint expression",
        "High complexity, no joint expression",
        "Joint expression, not high complexity"
    ],
    default="Neither"
)

candidates = ery[ery["candidate_high_complexity_joint"]].copy()

print(f"High complexity by both measures: {ery['high_complexity_both'].sum():,}")
print(f"Joint expression >=5 UMIs: {ery['joint_endocrine_exocrine_ge5'].sum():,}")
print(f"High-complexity joint-expression candidates: {len(candidates):,}")
print(
    "Candidates also meeting joint >=10 UMIs:",
    int(ery["candidate_high_complexity_joint_ge10"].sum())
)

if candidates.empty:
    raise ValueError(
        "No cells met the high-complexity and joint-expression criteria."
    )


# ---------------------------------------------------------------------
# TABLE 1: OVERALL GROUP SUMMARY
# ---------------------------------------------------------------------

summary = (
    ery.groupby("expression_group", observed=True)
    .agg(
        n_cells=("cell_id", "size"),
        median_total_umi=("nCount_RNA", "median"),
        median_detected_genes=("nFeature_RNA", "median"),
        median_erythroid_umi=("erythroid_umi", "median"),
        median_endocrine_umi=("endocrine_umi", "median"),
        median_exocrine_umi=("exocrine_umi", "median"),
        median_erythroid_genes=("erythroid_genes_detected", "median"),
        pct_erythroid_supported=("erythroid_supported", "mean")
    )
    .reset_index()
)

summary["pct_erythroid_supported"] *= 100
summary["pct_of_erythroblasts"] = (
    summary["n_cells"] / len(ery) * 100
)

summary.to_csv(OUT / "expression_group_summary.tsv", sep="\t", index=False)


# ---------------------------------------------------------------------
# TABLE 2: CANDIDATE CELL PROFILES
# ---------------------------------------------------------------------

candidate_columns = [
    "cell_id", "geo_sample", "ucsc_sample", "PCW",
    "nCount_RNA", "nFeature_RNA",
    "umi_complexity_percentile", "gene_complexity_percentile",
    "erythroid_umi", "erythroid_genes_detected",
    "endocrine_umi", "exocrine_umi",
    "pancreatic_umi", "erythroid_supported",
    "joint_endocrine_exocrine_ge10"
]

candidate_columns += [
    f"{g}_umi" for g in PROFILE_GENES
    if f"{g}_umi" in candidates.columns
]

candidate_table = candidates[candidate_columns].copy()
candidate_table = candidate_table.sort_values(
    ["geo_sample", "nCount_RNA"], ascending=[True, False]
)

candidate_table.to_csv(
    OUT / "high_complexity_joint_expression_candidate_cells.tsv",
    sep="\t", index=False
)


# ---------------------------------------------------------------------
# TABLE 3: SAMPLE-LEVEL DISTRIBUTION
# ---------------------------------------------------------------------

sample_summary = (
    ery.groupby(["geo_sample", "ucsc_sample"], observed=True)
    .agg(
        n_erythroblasts=("cell_id", "size"),
        n_high_complexity=("high_complexity_both", "sum"),
        n_joint_ge5=("joint_endocrine_exocrine_ge5", "sum"),
        n_candidates=("candidate_high_complexity_joint", "sum"),
        n_candidates_ge10=("candidate_high_complexity_joint_ge10", "sum")
    )
    .reset_index()
)

sample_summary["candidate_pct_of_erythroblasts"] = (
    sample_summary["n_candidates"] /
    sample_summary["n_erythroblasts"] * 100
)

sample_summary["candidate_pct_of_high_complexity"] = (
    sample_summary["n_candidates"] /
    sample_summary["n_high_complexity"].replace(0, np.nan) * 100
)

sample_summary.to_csv(
    OUT / "candidate_distribution_by_sample.tsv",
    sep="\t", index=False
)


# ---------------------------------------------------------------------
# TABLE 4: INDIVIDUAL GENE EXPRESSION
# ---------------------------------------------------------------------

gene_rows = []

for group_name, group in [
    ("All erythroblasts", ery),
    ("High-complexity joint candidates", candidates),
    (
        "Other erythroblasts",
        ery[~ery["candidate_high_complexity_joint"]]
    )
]:
    for gene in PROFILE_GENES:
        col = f"{gene}_umi"
        values = group[col]

        gene_rows.append({
            "group": group_name,
            "gene": gene,
            "n_cells": len(group),
            "pct_positive": (values > 0).mean() * 100,
            "pct_ge5_umi": (values >= 5).mean() * 100,
            "median_umi": values.median(),
            "mean_umi": values.mean(),
            "total_gene_umi": values.sum()
        })

gene_summary = pd.DataFrame(gene_rows)

gene_summary.to_csv(
    OUT / "gene_expression_by_candidate_group.tsv",
    sep="\t", index=False
)


# ---------------------------------------------------------------------
# TABLE 5: CANDIDATE CELL COMPLEXITY RELATIVE TO OTHER ERYTHROBLASTS
# ---------------------------------------------------------------------

candidate_vs_other = []

for group_name, group in [
    ("High-complexity joint candidates", candidates),
    ("Other erythroblasts", ery[~ery["candidate_high_complexity_joint"]])
]:
    candidate_vs_other.append({
        "group": group_name,
        "n_cells": len(group),
        "median_total_umi": safe_median(group["nCount_RNA"]),
        "median_detected_genes": safe_median(group["nFeature_RNA"]),
        "median_erythroid_umi": safe_median(group["erythroid_umi"]),
        "median_erythroid_genes": safe_median(group["erythroid_genes_detected"]),
        "median_endocrine_umi": safe_median(group["endocrine_umi"]),
        "median_exocrine_umi": safe_median(group["exocrine_umi"]),
        "pct_erythroid_supported": group["erythroid_supported"].mean() * 100
    })

candidate_vs_other = pd.DataFrame(candidate_vs_other)

candidate_vs_other.to_csv(
    OUT / "candidate_vs_other_erythroblasts.tsv",
    sep="\t", index=False
)


# ---------------------------------------------------------------------
# FIGURE 1: COMPLEXITY LANDSCAPE
# ---------------------------------------------------------------------

fig, ax = plt.subplots(figsize=(11, 8))

sns.scatterplot(
    data=ery,
    x="nCount_RNA",
    y="nFeature_RNA",
    hue="expression_group",
    hue_order=[
        "Neither",
        "Joint expression, not high complexity",
        "High complexity, no joint expression",
        "High complexity + joint expression"
    ],
    alpha=0.65,
    s=45,
    ax=ax
)

ax.set_xscale("log")
ax.set_yscale("log")
ax.set_title(
    "Erythroblast complexity and joint pancreatic expression",
    pad=15
)
ax.set_xlabel("Total UMI counts (log scale)")
ax.set_ylabel("Detected genes (log scale)")
ax.legend(
    title="Expression group",
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    fontsize=9
)

save_figure(fig, "figure_23_erythroblast_complexity_landscape.png")


# ---------------------------------------------------------------------
# FIGURE 2: COMPLEXITY COMPARISON
# ---------------------------------------------------------------------

plot_df = ery[
    ery["expression_group"].isin([
        "High complexity + joint expression",
        "High complexity, no joint expression",
        "Joint expression, not high complexity",
        "Neither"
    ])
].copy()

fig, axes = plt.subplots(1, 2, figsize=(16, 7))

sns.boxplot(
    data=plot_df,
    x="expression_group",
    y="nCount_RNA",
    showfliers=False,
    ax=axes[0]
)
axes[0].set_yscale("log")
axes[0].set_title("Total UMI counts")
axes[0].set_xlabel("")
axes[0].set_ylabel("Total UMI counts (log scale)")
axes[0].tick_params(axis="x", rotation=35)

sns.boxplot(
    data=plot_df,
    x="expression_group",
    y="nFeature_RNA",
    showfliers=False,
    ax=axes[1]
)
axes[1].set_yscale("log")
axes[1].set_title("Detected genes")
axes[1].set_xlabel("")
axes[1].set_ylabel("Detected genes (log scale)")
axes[1].tick_params(axis="x", rotation=35)

fig.suptitle("Cell complexity across expression groups", y=1.03)
fig.tight_layout()

save_figure(fig, "figure_24_complexity_comparison_by_expression_group.png")


# ---------------------------------------------------------------------
# FIGURE 3: CANDIDATE CELL MARKER HEATMAP
# ---------------------------------------------------------------------

# Select up to 40 candidate cells with the strongest combined
# endocrine and exocrine raw UMI signal.
candidates["combined_pancreatic_umi"] = (
    candidates["endocrine_umi"] + candidates["exocrine_umi"]
)

top_candidates = candidates.nlargest(
    min(40, len(candidates)),
    "combined_pancreatic_umi"
).copy()

heatmap_data = top_candidates[
    [f"{g}_umi" for g in PROFILE_GENES]
].copy()

heatmap_data.columns = PROFILE_GENES

# Normalise each cell's gene counts per 10,000 total UMI, then log1p.
heatmap_data = heatmap_data.div(
    top_candidates["nCount_RNA"].replace(0, np.nan),
    axis=0
) * 10000

heatmap_data = np.log1p(heatmap_data.fillna(0))

fig, ax = plt.subplots(figsize=(15, max(7, len(top_candidates) * 0.28)))

sns.heatmap(
    heatmap_data,
    cmap="mako",
    linewidths=0.15,
    linecolor="white",
    xticklabels=True,
    yticklabels=False,
    ax=ax,
    cbar_kws={"label": "log1p(normalised expression per 10,000 UMIs)"}
)

ax.set_title(
    "Marker expression in high-complexity joint-expression erythroblasts",
    pad=15
)
ax.set_xlabel("Marker genes")
ax.set_ylabel("Candidate cells (ranked by combined pancreatic UMIs)")
ax.tick_params(axis="x", rotation=45)

save_figure(fig, "figure_25_candidate_cell_marker_expression_heatmap.png")


# ---------------------------------------------------------------------
# FIGURE 4: SAMPLE DISTRIBUTION
# ---------------------------------------------------------------------

fig, ax = plt.subplots(figsize=(11, 7))

sns.barplot(
    data=sample_summary,
    x="ucsc_sample",
    y="candidate_pct_of_erythroblasts",
    color="steelblue",
    ax=ax
)

ax.set_title(
    "High-complexity joint-expression candidates across samples",
    pad=15
)
ax.set_xlabel("Sample")
ax.set_ylabel("Candidates (% of erythroblasts)")
ax.set_ylim(0, max(
    5,
    sample_summary["candidate_pct_of_erythroblasts"].max() * 1.2
))

for i, row in sample_summary.reset_index(drop=True).iterrows():
    ax.text(
        i,
        row["candidate_pct_of_erythroblasts"] + 0.5,
        f'{int(row["n_candidates"])}/{int(row["n_erythroblasts"])}',
        ha="center",
        fontsize=9
    )

save_figure(fig, "figure_26_candidate_distribution_across_samples.png")


# ---------------------------------------------------------------------
# REPORT
# ---------------------------------------------------------------------

n_candidates = len(candidates)
pct_candidates = n_candidates / len(ery) * 100
pct_candidate_ge10 = (
    ery["candidate_high_complexity_joint_ge10"].mean() * 100
)

candidate_median_umi = candidates["nCount_RNA"].median()
other_median_umi = ery.loc[
    ~ery["candidate_high_complexity_joint"], "nCount_RNA"
].median()

candidate_median_genes = candidates["nFeature_RNA"].median()
other_median_genes = ery.loc[
    ~ery["candidate_high_complexity_joint"], "nFeature_RNA"
].median()

candidate_erythroid_support = (
    candidates["erythroid_supported"].mean() * 100
)

report = f"""# High-complexity erythroblasts with joint pancreatic expression

## Objective

This analysis characterises erythroblasts that show both endocrine and
exocrine pancreatic-associated expression while also having high library
complexity.

The purpose is to determine whether the joint expression pattern is
concentrated in a distinct high-complexity subset.

## Dataset and selection criteria

- Total cells in input table: {len(df):,}
- Erythroblasts analysed: {len(ery):,}
- Samples: {ery['geo_sample'].nunique()}
- High complexity: top 10% within each sample for both total UMI counts
  and detected genes.
- Joint pancreatic expression: at least 5 endocrine UMIs and at least
  5 exocrine UMIs.

A stricter joint-expression threshold of at least 10 UMIs in each module
was also recorded.

## Main findings

- High-complexity joint-expression candidates: **{n_candidates:,}**
  ({pct_candidates:.2f}% of erythroblasts).
- Candidates also meeting the stricter joint >=10 threshold:
  **{pct_candidate_ge10:.2f}% of all erythroblasts**.
- Median total UMI counts in candidates: **{candidate_median_umi:.0f}**.
- Median total UMI counts in other erythroblasts: **{other_median_umi:.0f}**.
- Median detected genes in candidates: **{candidate_median_genes:.0f}**.
- Median detected genes in other erythroblasts: **{other_median_genes:.0f}**.
- Erythroid-supported candidates: **{candidate_erythroid_support:.2f}%**.

## Expression-group summary

{markdown_table(summary)}

## Candidate distribution by sample

{markdown_table(sample_summary)}

## Individual marker expression

The following table compares marker expression in all erythroblasts,
high-complexity joint-expression candidates and the remaining erythroblasts.

{markdown_table(gene_summary, max_rows=60)}

## Candidate versus other erythroblasts

{markdown_table(candidate_vs_other)}

## Figures

1. `figure_23_erythroblast_complexity_landscape.png`
2. `figure_24_complexity_comparison_by_expression_group.png`
3. `figure_25_candidate_cell_marker_expression_heatmap.png`
4. `figure_26_candidate_distribution_across_samples.png`

## Interpretation

This analysis identifies a subset of erythroblasts with high total UMI
counts, high detected-gene counts and joint endocrine-exocrine pancreatic
marker expression.

The presence of erythroid marker support in these cells indicates that
their erythroid-associated transcriptional signal remains detectable.
However, it does not establish the cellular origin of the pancreatic
transcripts.

High RNA content and high gene complexity can be associated with
biological differences in RNA content, technical capture variation or
multiplets. Ambient RNA and other technical explanations also remain
possible.

The analysis is descriptive. It does not establish that these cells are
doublets, contaminated cells, or genuine erythroblasts expressing a
pancreatic programme.

## Important limitations

- The high-complexity definition is relative to each sample, not an
  absolute biological threshold.
- The analysis uses six samples. Cells within a sample are not independent
  biological replicates.
- The available cell-level table contains the selected erythroid and
  pancreatic marker panels. It does not contain a sufficiently broad
  set of unrelated lineage markers to test all alternative cell identities.
- No raw-read, empty-droplet or ambient-RNA model is used here.
- Marker detection alone does not establish cell identity or lineage.

## Overall conclusion

Joint endocrine-exocrine pancreatic marker detection is associated with
high cell complexity among the annotated erythroblasts. This strengthens
the need to account for RNA content and transcript detection when
interpreting the apparent pancreatic signal.

The findings do not, on their own, resolve whether the signal is
biological or technical. They provide a final descriptive characterisation
of the high-complexity subset before moving on from this diagnostic
investigation.
"""

DOC.write_text(report)

print("\n" + "=" * 75)
print("SCRIPT 22 COMPLETED")
print("=" * 75)
print(f"Erythroblasts: {len(ery):,}")
print(f"High-complexity joint candidates: {n_candidates:,} ({pct_candidates:.2f}%)")
print(f"Results: {OUT}")
print(f"Figures: {FIG}")
print(f"Report:  {DOC}")
print("\nGenerated figures:")
for p in sorted(FIG.glob("figure_2*.png")):
    print(" ", p.name)
