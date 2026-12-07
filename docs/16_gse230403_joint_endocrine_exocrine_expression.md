# Joint Endocrine–Exocrine Expression in Erythroblasts

## Objective

This analysis investigates whether endocrine and exocrine pancreatic-associated transcripts occur together within individual erythroblasts in the GSE230403 fetal pancreas single-nucleus dataset.

The analysis examines module-level expression patterns, individual gene-pair co-expression, sample consistency and cell-library complexity.

## Methods

The analysis included 887 cells annotated as erythroblasts. Endocrine expression was calculated from INS, GCG, SST and PPY. Exocrine expression was calculated from CPA1, PRSS1, CTRB1 and AMY2A.

Module expression was defined as the sum of raw UMI counts across the genes in each module. Expression patterns were classified using thresholds of at least 5 and at least 10 module UMIs.

Erythroid support was recalculated as at least 5 UMIs across the 15-gene erythroid panel and detection of at least 3 erythroid genes.

Normalised module expression was calculated as module UMIs divided by total cell UMIs and multiplied by 10,000.

## Module expression patterns

| threshold_umi | expression_pattern | n_cells | pct_erythroblasts |
| --- | --- | --- | --- |
| 5 | Both endocrine and exocrine | 445 | 50.169 |
| 5 | Endocrine only | 45 | 5.073 |
| 5 | Exocrine only | 245 | 27.621 |
| 5 | Neither | 152 | 17.136 |
| 10 | Both endocrine and exocrine | 163 | 18.377 |
| 10 | Endocrine only | 26 | 2.931 |
| 10 | Exocrine only | 247 | 27.847 |
| 10 | Neither | 451 | 50.846 |

## Individual endocrine-exocrine gene pairs

The following table reports the percentage of erythroblasts with at least 5 UMIs for both genes in each pair.

| endocrine_gene | exocrine_gene | n_both_ge5 | pct_both_ge5 |
| --- | --- | --- | --- |
| INS | CPA1 | 157 | 17.700 |
| SST | CPA1 | 123 | 13.867 |
| INS | PRSS1 | 98 | 11.048 |
| SST | PRSS1 | 66 | 7.441 |
| INS | CTRB1 | 57 | 6.426 |
| GCG | CPA1 | 47 | 5.299 |
| SST | CTRB1 | 44 | 4.961 |
| GCG | PRSS1 | 30 | 3.382 |
| GCG | CTRB1 | 21 | 2.368 |
| INS | AMY2A | 0 | 0.000 |
| GCG | AMY2A | 0 | 0.000 |
| SST | AMY2A | 0 | 0.000 |
| PPY | CPA1 | 0 | 0.000 |
| PPY | PRSS1 | 0 | 0.000 |
| PPY | CTRB1 | 0 | 0.000 |
| PPY | AMY2A | 0 | 0.000 |

## Sample-level patterns

| geo_sample | ucsc_sample | PCW | n_erythroblasts | both_endocrine_and_exocrine_ge5_pct | both_endocrine_and_exocrine_ge10_pct | endocrine_only_ge5_pct | exocrine_only_ge5_pct |
| --- | --- | --- | --- | --- | --- | --- | --- |
| GSM7221604 | S1 | 14.000 | 106 | 58.491 | 25.472 | 8.491 | 16.981 |
| GSM7221605 | S2 | 14.000 | 206 | 35.437 | 13.592 | 2.427 | 36.408 |
| GSM7221606 | S3 | 16.000 | 62 | 59.677 | 17.742 | 14.516 | 14.516 |
| GSM7221607 | S4 | 16.000 | 96 | 55.208 | 15.625 | 2.083 | 26.042 |
| GSM7221608 | S5 | 18.000 | 253 | 46.245 | 12.648 | 5.534 | 31.225 |
| GSM7221609 | S6 | 18.000 | 164 | 62.805 | 30.488 | 3.659 | 23.780 |

## Cell complexity

| threshold_umi | expression_pattern | n_cells | median_library_size | mean_library_size | median_detected_genes | median_endocrine_umi | median_exocrine_umi | median_erythroid_umi | pct_erythroid_supported |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 5 | Both endocrine and exocrine | 445 | 9031.000 | 10766.254 | 3711.000 | 8.000 | 16.000 | 46.000 | 98.652 |
| 5 | Endocrine only | 45 | 2268.000 | 3470.756 | 1381.000 | 6.000 | 3.000 | 35.000 | 97.778 |
| 5 | Exocrine only | 245 | 3018.000 | 4201.131 | 1788.000 | 3.000 | 8.000 | 29.000 | 97.551 |
| 5 | Neither | 152 | 1385.000 | 2386.533 | 777.500 | 2.000 | 3.000 | 27.000 | 96.053 |
| 10 | Both endocrine and exocrine | 163 | 13458.000 | 15342.736 | 4770.000 | 14.000 | 35.000 | 53.000 | 98.773 |
| 10 | Endocrine only | 26 | 6228.000 | 7076.846 | 2776.000 | 12.500 | 7.000 | 53.500 | 100.000 |
| 10 | Exocrine only | 247 | 7678.000 | 9007.287 | 3373.000 | 6.000 | 19.000 | 39.000 | 97.571 |
| 10 | Neither | 451 | 2000.000 | 3169.696 | 1160.000 | 3.000 | 5.000 | 31.000 | 97.561 |

## Interpretation considerations

- Co-detection of endocrine and exocrine transcripts does not establish that erythroblasts genuinely express pancreatic differentiation programmes.
- A cell with transcripts from both modules may reflect biological expression, ambient RNA, technical effects, cell multiplets, or a combination of factors.
- Higher library complexity can increase the probability of detecting multiple genes. The complexity summaries should therefore be considered when interpreting co-expression.
- The six GEO samples provide the relevant sample-level context. Individual cells and gene pairs are not independent biological replicates.
- The other cell types in the dataset are heterogeneous, so this analysis does not identify the source of any unexpected transcripts.

## Figures

1. `figure_15_joint_module_expression_patterns.png` – module expression patterns at two thresholds.
2. `figure_16_endocrine_exocrine_gene_pair_heatmap.png` – individual endocrine-exocrine gene-pair co-expression.
3. `figure_17_joint_expression_across_samples.png` – sample-level frequency of cells expressing both modules.
4. `figure_18_endocrine_vs_exocrine_cell_expression.png` – normalised module expression within individual erythroblasts, stratified by erythroid support.

## Output files

Results directory: `results/pancreatic_signal_diagnostics/joint_expression`

Figures directory: `figures/pancreatic_signal_diagnostics/joint_expression`

## Overall conclusion

The results should be interpreted as a characterisation of transcript co-detection in cells annotated as erythroblasts. They are not, by themselves, evidence of cell contamination, multiplets, or genuine pancreatic gene expression by erythroblasts. These possibilities require additional evidence.
