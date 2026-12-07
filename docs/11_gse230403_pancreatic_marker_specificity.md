# Pancreatic marker expression specificity in GSE230403

## Objective

This analysis examines whether pancreatic marker detection in the
GSE230403 fetal pancreas reference is specific to expected cell
populations or is broadly distributed across annotated populations.

## Dataset

- Total cells analysed: 76,391
- Annotated cell populations: 31
- GEO samples: 6
- Marker genes examined: 19

## Marker programmes

- **Progenitor:** PDX1, NKX6-1, NKX2-2, NEUROG3, FOXA2, GATA6, HNF1B, EPCAM
- **Endocrine:** INS, GCG, SST, PPY
- **Exocrine:** CPA1, PRSS1, CTRB1, AMY2A, REG1A
- **Ductal:** KRT19, SOX9, EPCAM, HNF1B

## Interpretation guidance

Detection of one or more marker transcripts does not establish
cell identity. Low-level counts may reflect background RNA,
ambient transcripts, or other technical and biological effects.

The percentage of cells with at least two detected genes is a
descriptive co-detection measure, not proof of a coherent lineage
programme. Expression magnitude and cell-type specificity must
also be considered.

Normalised expression is calculated as marker UMIs divided by
total cell UMIs, multiplied by 10,000.

The six samples represent three developmental stages with two
samples per stage. Sample comparisons should not be interpreted
as independent biological replication without considering the
study design.

## Erythroblast module summary

- Progenitor: 21.98% detect at least two markers; median expression 0.000 UMIs per 10,000.
- Endocrine: 80.38% detect at least two markers; median expression 10.383 UMIs per 10,000.
- Exocrine: 89.97% detect at least two markers; median expression 27.195 UMIs per 10,000.
- Ductal: 12.29% detect at least two markers; median expression 0.000 UMIs per 10,000.

## Outputs

- `figure1_marker_specificity`: individual gene detection and expression
- `figure2_expression_distributions`: module expression distributions
- `figure3_module_coherence`: multi-marker detection heatmap
- `figure4_sample_consistency`: sample-level comparison

## Important limitation

This analysis uses the deposited expression counts and available
cell annotations. It cannot independently establish the cellular
origin of low-abundance transcripts or prove ambient RNA contamination.
Further investigation is required before assigning a cause to
broad marker detection.
