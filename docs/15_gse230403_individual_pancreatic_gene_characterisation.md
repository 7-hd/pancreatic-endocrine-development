# Individual pancreatic gene characterisation in GSE230403

## Objective

This analysis examines individual endocrine and exocrine pancreatic genes in annotated erythroblasts. It evaluates detection frequency, expression concentration, sample consistency, association with library size and within-sample depth-matched differences.

## Dataset

- Total cells in input: 76,391
- Erythroblast cells: 887
- Other cells: 75,504
- Samples: 6

## Individual-gene expression

The table reports raw UMI detection thresholds and normalised expression separately. Normalised expression is gene UMI divided by total matrix UMI, multiplied by 10,000.

| module    | gene   |   pct_positive |   pct_ge5_umi |   pct_ge10_umi |   median_normalised_all_cells |   mean_normalised_all_cells |
|:----------|:-------|---------------:|--------------:|---------------:|------------------------------:|----------------------------:|
| Endocrine | INS    |         81.962 |        20.519 |          4.735 |                         3.807 |                       7.098 |
| Endocrine | GCG    |         61.443 |         5.524 |          1.466 |                         1.279 |                       3.694 |
| Endocrine | SST    |         76.212 |        15.107 |          2.255 |                         2.838 |                       5.805 |
| Endocrine | PPY    |          0.113 |         0     |          0     |                         0     |                       0.004 |
| Exocrine  | CPA1   |         97.294 |        59.526 |         32.92  |                        15.81  |                      22.918 |
| Exocrine  | PRSS1  |         79.594 |        25.479 |         10.598 |                         4.532 |                       7.638 |
| Exocrine  | CTRB1  |         57.046 |        12.627 |          3.833 |                         1.286 |                       3.059 |
| Exocrine  | AMY2A  |          0     |         0     |          0     |                         0     |                       0     |

## Expression concentration

The concentration analysis ranks erythroblasts by each gene's raw UMI count and calculates the share of total gene UMIs contributed by the highest-expressing 1%, 5%, 10% and 20% of cells. This helps distinguish broadly distributed signal from signal concentrated in a small subset.

## Within-sample depth-matched comparison

Cells were assigned total-UMI deciles independently within each sample. Within each sample-by-decile stratum containing both erythroblasts and other cells, median normalised gene expression was compared. The paired difference is erythroblast median minus other-cell median.

| gene   |   matched_strata |   median_erythroblast |   median_other |   median_paired_difference |   pct_strata_erythroblast_higher |
|:-------|-----------------:|----------------------:|---------------:|---------------------------:|---------------------------------:|
| AMY2A  |               58 |                 0     |          0     |                      0     |                            0     |
| CPA1   |               58 |                11.886 |         12.83  |                      0.065 |                           51.724 |
| CTRB1  |               58 |                 1.406 |          1.669 |                     -0.015 |                           36.207 |
| GCG    |               58 |                 1.522 |          1.137 |                      0.108 |                           60.345 |
| INS    |               58 |                 3.387 |          2.282 |                      1.028 |                           84.483 |
| PPY    |               58 |                 0     |          0     |                      0     |                            0     |
| PRSS1  |               58 |                 3.842 |          3.501 |                      0.147 |                           55.172 |
| SST    |               58 |                 2.811 |          1.813 |                      1.035 |                           77.586 |

## Interpretation cautions

- Other cells form a heterogeneous comparison group and include pancreatic cell types that naturally express these genes.
- Depth matching uses UMI deciles, not exact one-to-one cell matching.
- Six samples provide limited independent biological replication. Matched strata and individual cells are not independent biological replicates.
- Low-level transcript detection alone does not establish biological expression, contamination, ambient RNA or multiplets.
- Correlations with total UMI and detected genes are descriptive; normalisation itself can affect relationships with library size.

## Figures

- Figure 12: individual-gene detection thresholds.
- Figure 13: concentration of gene UMIs among the highest-expressing cells.
- Figure 14: depth-matched individual-gene differences.

