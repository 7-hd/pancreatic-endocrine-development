# Erythroid marker expression in GSE230403

## 1. Objective

This analysis examines erythroid-associated gene expression across
annotated cell populations in the human fetal pancreas GSE230403
single-nucleus RNA-seq dataset.

The annotated erythroblast population serves as a reference for
investigating erythroid-associated expression in GSE197064.

## 2. Dataset overview

- Total cells: 76,391
- Annotated cells analysed: 73,274
- Annotated cell types: 30
- Original features: 33,537
- Unique gene symbols after aggregation: 33,513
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

Haemoglobin markers: HBG2, HBG1, HBA1, HBA2, HBB, HBD, HBE1

Other erythroid-associated markers:
GYPA, GYPB, ALAS2, SLC4A1, AHSP, KLF1, TFRC, EPOR, BPGM, CA1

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

| gene | marker_group | n_cells | n_positive | pct_positive | mean_umi_all_cells |
| --- | --- | --- | --- | --- | --- |
| HBG2 | haemoglobin | 887 | 0 | 0.0 | 0.0 |
| HBG1 | haemoglobin | 887 | 91 | 10.259 | 0.129 |
| HBA1 | haemoglobin | 887 | 821 | 92.559 | 10.37 |
| HBA2 | haemoglobin | 887 | 807 | 90.981 | 11.205 |
| HBB | haemoglobin | 887 | 450 | 50.733 | 1.711 |
| HBD | haemoglobin | 887 | 59 | 6.652 | 0.077 |
| HBE1 | haemoglobin | 887 | 0 | 0.0 | 0.0 |
| GYPA | other_erythroid | 887 | 662 | 74.634 | 3.095 |
| GYPB | other_erythroid | 887 | 663 | 74.746 | 2.945 |
| ALAS2 | other_erythroid | 887 | 704 | 79.369 | 2.937 |
| SLC4A1 | other_erythroid | 887 | 797 | 89.853 | 7.05 |
| AHSP | other_erythroid | 887 | 360 | 40.586 | 0.949 |
| KLF1 | other_erythroid | 887 | 391 | 44.081 | 0.746 |
| TFRC | other_erythroid | 887 | 824 | 92.897 | 9.415 |
| EPOR | other_erythroid | 887 | 431 | 48.591 | 1.027 |
| BPGM | other_erythroid | 887 | 262 | 29.538 | 0.409 |
| CA1 | other_erythroid | 887 | 57 | 6.426 | 0.082 |

### Erythroblast co-expression

| criterion | n_cells | n_positive | pct_positive |
| --- | --- | --- | --- |
| at_least_1_haemoglobin_gene | 887 | 866 | 97.632 |
| at_least_2_haemoglobin_genes | 887 | 786 | 88.613 |
| at_least_3_haemoglobin_genes | 887 | 475 | 53.551 |
| at_least_2_other_erythroid_genes | 887 | 868 | 97.858 |
| at_least_3_other_erythroid_genes | 887 | 828 | 93.348 |
| both_groups_at_least_2_genes | 887 | 773 | 87.148 |

### Erythroblast expression by sample

| ucsc_sample | gene | marker_group | n_cells | n_positive | pct_positive |
| --- | --- | --- | --- | --- | --- |
| S1 | HBG2 | haemoglobin | 106 | 0 | 0.0 |
| S1 | HBG1 | haemoglobin | 106 | 13 | 12.264 |
| S1 | HBA1 | haemoglobin | 106 | 95 | 89.623 |
| S1 | HBA2 | haemoglobin | 106 | 102 | 96.226 |
| S1 | HBB | haemoglobin | 106 | 59 | 55.66 |
| S1 | HBD | haemoglobin | 106 | 7 | 6.604 |
| S1 | HBE1 | haemoglobin | 106 | 0 | 0.0 |
| S1 | GYPA | other_erythroid | 106 | 95 | 89.623 |
| S1 | GYPB | other_erythroid | 106 | 86 | 81.132 |
| S1 | ALAS2 | other_erythroid | 106 | 79 | 74.528 |
| S1 | SLC4A1 | other_erythroid | 106 | 95 | 89.623 |
| S1 | AHSP | other_erythroid | 106 | 55 | 51.887 |
| S1 | KLF1 | other_erythroid | 106 | 54 | 50.943 |
| S1 | TFRC | other_erythroid | 106 | 103 | 97.17 |
| S1 | EPOR | other_erythroid | 106 | 51 | 48.113 |
| S1 | BPGM | other_erythroid | 106 | 27 | 25.472 |
| S1 | CA1 | other_erythroid | 106 | 3 | 2.83 |
| S2 | HBG2 | haemoglobin | 206 | 0 | 0.0 |
| S2 | HBG1 | haemoglobin | 206 | 21 | 10.194 |
| S2 | HBA1 | haemoglobin | 206 | 195 | 94.66 |
| S2 | HBA2 | haemoglobin | 206 | 196 | 95.146 |
| S2 | HBB | haemoglobin | 206 | 89 | 43.204 |
| S2 | HBD | haemoglobin | 206 | 11 | 5.34 |
| S2 | HBE1 | haemoglobin | 206 | 0 | 0.0 |
| S2 | GYPA | other_erythroid | 206 | 143 | 69.417 |
| S2 | GYPB | other_erythroid | 206 | 150 | 72.816 |
| S2 | ALAS2 | other_erythroid | 206 | 160 | 77.67 |
| S2 | SLC4A1 | other_erythroid | 206 | 176 | 85.437 |
| S2 | AHSP | other_erythroid | 206 | 88 | 42.718 |
| S2 | KLF1 | other_erythroid | 206 | 72 | 34.951 |
| S2 | TFRC | other_erythroid | 206 | 183 | 88.835 |
| S2 | EPOR | other_erythroid | 206 | 99 | 48.058 |
| S2 | BPGM | other_erythroid | 206 | 51 | 24.757 |
| S2 | CA1 | other_erythroid | 206 | 19 | 9.223 |
| S3 | HBG2 | haemoglobin | 62 | 0 | 0.0 |
| S3 | HBG1 | haemoglobin | 62 | 7 | 11.29 |
| S3 | HBA1 | haemoglobin | 62 | 54 | 87.097 |
| S3 | HBA2 | haemoglobin | 62 | 55 | 88.71 |
| S3 | HBB | haemoglobin | 62 | 27 | 43.548 |
| S3 | HBD | haemoglobin | 62 | 4 | 6.452 |
| S3 | HBE1 | haemoglobin | 62 | 0 | 0.0 |
| S3 | GYPA | other_erythroid | 62 | 45 | 72.581 |
| S3 | GYPB | other_erythroid | 62 | 41 | 66.129 |
| S3 | ALAS2 | other_erythroid | 62 | 52 | 83.871 |
| S3 | SLC4A1 | other_erythroid | 62 | 56 | 90.323 |
| S3 | AHSP | other_erythroid | 62 | 23 | 37.097 |
| S3 | KLF1 | other_erythroid | 62 | 30 | 48.387 |
| S3 | TFRC | other_erythroid | 62 | 55 | 88.71 |
| S3 | EPOR | other_erythroid | 62 | 28 | 45.161 |
| S3 | BPGM | other_erythroid | 62 | 23 | 37.097 |
| S3 | CA1 | other_erythroid | 62 | 5 | 8.065 |
| S4 | HBG2 | haemoglobin | 96 | 0 | 0.0 |
| S4 | HBG1 | haemoglobin | 96 | 6 | 6.25 |
| S4 | HBA1 | haemoglobin | 96 | 90 | 93.75 |
| S4 | HBA2 | haemoglobin | 96 | 91 | 94.792 |
| S4 | HBB | haemoglobin | 96 | 50 | 52.083 |
| S4 | HBD | haemoglobin | 96 | 6 | 6.25 |
| S4 | HBE1 | haemoglobin | 96 | 0 | 0.0 |
| S4 | GYPA | other_erythroid | 96 | 71 | 73.958 |
| S4 | GYPB | other_erythroid | 96 | 77 | 80.208 |
| S4 | ALAS2 | other_erythroid | 96 | 72 | 75.0 |
| S4 | SLC4A1 | other_erythroid | 96 | 88 | 91.667 |
| S4 | AHSP | other_erythroid | 96 | 42 | 43.75 |
| S4 | KLF1 | other_erythroid | 96 | 53 | 55.208 |
| S4 | TFRC | other_erythroid | 96 | 91 | 94.792 |
| S4 | EPOR | other_erythroid | 96 | 50 | 52.083 |
| S4 | BPGM | other_erythroid | 96 | 29 | 30.208 |
| S4 | CA1 | other_erythroid | 96 | 10 | 10.417 |
| S5 | HBG2 | haemoglobin | 253 | 0 | 0.0 |
| S5 | HBG1 | haemoglobin | 253 | 27 | 10.672 |
| S5 | HBA1 | haemoglobin | 253 | 233 | 92.095 |
| S5 | HBA2 | haemoglobin | 253 | 205 | 81.028 |
| S5 | HBB | haemoglobin | 253 | 131 | 51.779 |
| S5 | HBD | haemoglobin | 253 | 13 | 5.138 |
| S5 | HBE1 | haemoglobin | 253 | 0 | 0.0 |
| S5 | GYPA | other_erythroid | 253 | 178 | 70.356 |
| S5 | GYPB | other_erythroid | 253 | 186 | 73.518 |
| S5 | ALAS2 | other_erythroid | 253 | 202 | 79.842 |
| S5 | SLC4A1 | other_erythroid | 253 | 237 | 93.676 |
| S5 | AHSP | other_erythroid | 253 | 92 | 36.364 |
| S5 | KLF1 | other_erythroid | 253 | 109 | 43.083 |
| S5 | TFRC | other_erythroid | 253 | 240 | 94.862 |
| S5 | EPOR | other_erythroid | 253 | 118 | 46.64 |
| S5 | BPGM | other_erythroid | 253 | 83 | 32.806 |
| S5 | CA1 | other_erythroid | 253 | 9 | 3.557 |
| S6 | HBG2 | haemoglobin | 164 | 0 | 0.0 |
| S6 | HBG1 | haemoglobin | 164 | 17 | 10.366 |
| S6 | HBA1 | haemoglobin | 164 | 154 | 93.902 |
| S6 | HBA2 | haemoglobin | 164 | 158 | 96.341 |
| S6 | HBB | haemoglobin | 164 | 94 | 57.317 |
| S6 | HBD | haemoglobin | 164 | 18 | 10.976 |
| S6 | HBE1 | haemoglobin | 164 | 0 | 0.0 |
| S6 | GYPA | other_erythroid | 164 | 130 | 79.268 |
| S6 | GYPB | other_erythroid | 164 | 123 | 75.0 |
| S6 | ALAS2 | other_erythroid | 164 | 139 | 84.756 |
| S6 | SLC4A1 | other_erythroid | 164 | 145 | 88.415 |
| S6 | AHSP | other_erythroid | 164 | 60 | 36.585 |
| S6 | KLF1 | other_erythroid | 164 | 73 | 44.512 |
| S6 | TFRC | other_erythroid | 164 | 152 | 92.683 |
| S6 | EPOR | other_erythroid | 164 | 85 | 51.829 |
| S6 | BPGM | other_erythroid | 164 | 49 | 29.878 |
| S6 | CA1 | other_erythroid | 164 | 11 | 6.707 |

## 5. Haemoglobin expression outside erythroblasts

Top non-erythroblast populations ranked by mean percentage of cells
expressing individual haemoglobin genes:

| Celltype | mean_gene_positive_percentage |
| --- | --- |
| Ductal ECM | 9.178 |
| Stromal | 9.176 |
| Ducto-Acinar | 8.185 |
| Phagocytic Macrophage | 7.821 |
| Mono-Macrophage | 7.704 |
| Endothelial | 7.364 |
| Endothelial Lymphatic | 7.08 |
| B lymphocyte | 7.002 |
| Neuron | 6.944 |
| Mesenchyme Proliferating | 6.889 |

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
