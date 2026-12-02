#!/usr/bin/env python3
"""
Generate exploratory QC plots for GSE197064.

All cells are retained. These plots are descriptive and do not
apply filtering thresholds.
"""

from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

INPUT = Path("results/quality_control/cell_qc_metrics.tsv")
OUT = Path("figures/quality_control")
OUT.mkdir(parents=True, exist_ok=True)

qc = pd.read_csv(INPUT, sep="\t")

libraries = sorted(qc["library"].dropna().unique())

# Consistent library ordering across all figures.
library_data = [
    qc.loc[qc["library"] == library]
    for library in libraries
]

def save_boxplot(data, labels, ylabel, title, filename, log=False):
    fig, ax = plt.subplots(figsize=(9, 5))

    ax.boxplot(
        data,
        tick_labels=labels,
        showfliers=False,
        patch_artist=False
    )

    if log:
        ax.set_yscale("log")

    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.set_xlabel("Sequencing library")
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(OUT / filename, dpi=300)
    plt.close(fig)


# 1. Total RNA UMI counts.
save_boxplot(
    [g["total_umi"] for g in library_data],
    libraries,
    "Total RNA UMIs per cell",
    "RNA library size by sequencing library",
    "qc_total_umi_by_library.png",
    log=True,
)

# 2. Number of detected genes.
save_boxplot(
    [g["detected_genes"] for g in library_data],
    libraries,
    "Detected genes per cell",
    "Detected genes by sequencing library",
    "qc_detected_genes_by_library.png",
)

# 3. Mitochondrial percentage.
save_boxplot(
    [g["mitochondrial_pct"] for g in library_data],
    libraries,
    "Mitochondrial UMIs (%)",
    "Mitochondrial RNA percentage by sequencing library",
    "qc_mitochondrial_percentage_by_library.png",
)

# 4. Total UMI versus detected genes.
fig, ax = plt.subplots(figsize=(8, 6))

for library, group in qc.groupby("library"):
    ax.scatter(
        group["total_umi"],
        group["detected_genes"],
        s=5,
        alpha=0.25,
        label=library,
    )

ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("Total RNA UMIs per cell")
ax.set_ylabel("Detected genes per cell")
ax.set_title("RNA library size versus detected genes")
ax.legend(markerscale=3, fontsize=8)
ax.grid(alpha=0.2)

fig.tight_layout()
fig.savefig(OUT / "qc_umi_vs_detected_genes.png", dpi=300)
plt.close(fig)

# 5. Detected genes by developmental stage.
stage_data = qc.dropna(subset=["developmental_stage"])

stages = sorted(
    stage_data["developmental_stage"].unique(),
    key=lambda x: int(x.replace("PCW", ""))
)

fig, ax = plt.subplots(figsize=(9, 5))

ax.boxplot(
    [
        stage_data.loc[
            stage_data["developmental_stage"] == stage,
            "detected_genes"
        ]
        for stage in stages
    ],
    tick_labels=stages,
    showfliers=False,
)

ax.set_xlabel("Developmental stage")
ax.set_ylabel("Detected genes per cell")
ax.set_title("Detected genes across developmental stages")
ax.grid(axis="y", alpha=0.25)

fig.tight_layout()
fig.savefig(OUT / "qc_detected_genes_by_stage.png", dpi=300)
plt.close(fig)

# Record descriptive counts of extreme observations.
extremes = qc.groupby("library").agg(
    cells=("barcode", "size"),
    low_gene_count=("detected_genes", lambda x: (x < 200).sum()),
    high_mito_pct=("mitochondrial_pct", lambda x: (x > 20).sum()),
    very_high_mito_pct=("mitochondrial_pct", lambda x: (x > 50).sum()),
).reset_index()

extremes.to_csv(
    OUT / "exploratory_qc_counts.tsv",
    sep="\t",
    index=False,
)

print("QC FIGURES CREATED")
print(f"Output directory: {OUT}")

for file in sorted(OUT.iterdir()):
    print(file)

print("\nExploratory counts (not filtering decisions):")
print(extremes.to_string(index=False))
