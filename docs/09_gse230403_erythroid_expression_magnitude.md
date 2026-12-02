# Quantifying Erythroid-Associated Expression in GSE230403

## 1. Purpose

This analysis quantifies the magnitude and coordination of erythroid-associated
gene expression in annotated human fetal pancreatic cell populations.

It is a supporting dataset-characterisation analysis for the main project:

**Robustness of Inferred Pancreatic Endocrine Developmental Trajectories
Across Computational and Sampling Conditions.**

The analysis investigates whether erythroid-associated expression outside
annotated erythroblasts is isolated or coordinated across multiple marker genes.

## 2. Dataset and expression measurements

- Input: `data/processed/GSE230403/GSE230403_annotated.h5ad`
- Total cells: 76,391
- Annotated cells: 73,274
- Unannotated cells: 3,117
- Samples: 6
- Expression data: original sparse int32 UMI counts
- Processing: chunked extraction from the backed AnnData matrix

Duplicate Ensembl features sharing a gene symbol were aggregated before
marker counts were calculated.

## 3. Marker groups

**Haemoglobin genes:** HBG2, HBG1, HBA1, HBA2, HBB, HBD, HBE1

**Other erythroid-associated genes:** GYPA, GYPB, ALAS2, SLC4A1, AHSP, KLF1, TFRC, EPOR, BPGM, CA1

For each cell, the analysis calculated raw marker UMI counts, the number of
detected genes in each marker group, and marker UMI counts per 10,000 total UMIs.

## 4. Erythroblast reference

| n_cells | pct_at_least_2_haemoglobin | pct_at_least_2_other_erythroid | pct_both_groups_at_least_2 | median_total_erythroid_umi_per_10k |
| --- | --- | --- | --- | --- |
| 887.00 | 88.61 | 97.86 | 87.15 | 81.40 |

## 5. Non-erythroblast populations with the highest marker burden

These populations are ranked by median erythroid-associated marker UMI
counts per 10,000 total UMIs.

| Celltype | n_cells | pct_at_least_2_haemoglobin | pct_at_least_2_other_erythroid | pct_both_groups_at_least_2 | median_total_erythroid_umi_per_10k |
| --- | --- | --- | --- | --- | --- |
| Mono-Macrophage | 1298.00 | 11.33 | 9.48 | 2.47 | 1.80 |
| Stromal | 137.00 | 16.06 | 10.95 | 5.11 | 1.49 |
| Dendritic Cell | 138.00 | 7.97 | 11.59 | 2.17 | 1.40 |
| Delta | 1603.00 | 9.36 | 17.84 | 2.99 | 1.34 |
| Phagocytic Macrophage | 137.00 | 10.95 | 14.60 | 4.38 | 1.29 |
| Alpha | 2819.00 | 6.53 | 17.67 | 2.55 | 1.14 |
| Ducto-Acinar | 1206.00 | 10.86 | 17.91 | 3.90 | 1.13 |
| Ductal Maturing | 3313.00 | 4.29 | 7.00 | 0.81 | 1.07 |
| Ductal ECM | 523.00 | 14.15 | 11.85 | 3.25 | 1.07 |
| Beta | 1025.00 | 7.02 | 16.59 | 2.44 | 1.06 |

## 6. Interpretation and limitations

Detection of multiple haemoglobin genes does not, by itself, establish
erythroid cell identity.

Likewise, detection of multiple other erythroid-associated genes does not
prove that a pancreatic cell has adopted an erythroid transcriptional identity.

The combined criterion requiring at least two genes from each marker group
is a descriptive measure of coordinated expression, not a validated
cell-identity classifier.

Potential explanations for marker detection outside erythroblasts include:

- Ambient RNA.
- Doublets or multiplets.
- Biological expression in non-erythroid cells.
- Phagocytosed cellular material.
- Other sample-processing or technical effects.

The analysis uses raw counts and library-size-normalised marker burden.
Normalisation does not eliminate differences in RNA capture or cell
composition between samples.

GSE230403 is a single-nucleus RNA-sequencing dataset. It should not be
assumed to have the same capture characteristics as the whole-cell
GSE197064 dataset.

The six samples are not six independent studies. Sample-level consistency
is descriptive and should not be interpreted as independent biological
replication without further information about the experimental design.

## 7. Outputs

### Tables

- `erythroid_cell_level_expression_metrics.tsv.gz`
- `erythroid_expression_magnitude_by_celltype.tsv`
- `erythroid_expression_magnitude_by_celltype_sample.tsv`
- `erythroid_gene_expression_magnitude_by_celltype.tsv`
- `erythroid_gene_expression_magnitude_by_celltype_sample.tsv`

### Figures

- `erythroid_coexpression_magnitude_by_celltype.png`
- `erythroid_marker_burden_by_celltype.png`
- `erythroid_coexpression_across_samples.png`

## 8. Relevance to the main research question

This analysis helps characterise cell populations before trajectory
reconstruction and provides evidence for evaluating the sensitivity of
cell-population composition to marker-based interpretation.

It does not change the original project research question or title.
