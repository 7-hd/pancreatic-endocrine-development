# Depth-Stratified Joint Pancreatic Expression in Erythroblasts

## Objective

This analysis investigates whether joint endocrine-exocrine pancreatic transcript detection in erythroblasts remains evident across comparable cellular complexity ranges.

## Methods

The analysis included 887 erythroblasts from six GEO samples in GSE230403.

Cells were assigned to ten within-sample deciles using total UMI counts and, separately, detected-gene counts. This means each sample was stratified independently rather than pooling cells from different samples before calculating deciles.

For descriptive comparisons, deciles 1–3 were classified as low complexity, deciles 4–7 as intermediate complexity, and deciles 8–10 as high complexity.

Endocrine expression was defined using INS, GCG, SST and PPY. Exocrine expression was defined using CPA1, PRSS1, CTRB1 and AMY2A. Joint expression was assessed at module thresholds of at least 5 and at least 10 UMIs.

Sample-level percentages were calculated first. Across-sample summaries report the mean or median of those sample-level percentages, giving each sample equal weight in the summary.

## Joint expression across total UMI deciles

| decile | n_samples | total_cells | mean_sample_both_ge5_pct | mean_sample_both_ge10_pct |
| --- | --- | --- | --- | --- |
| 1.000 | 6.000 | 92.000 | 10.348 | 0.000 |
| 2.000 | 6.000 | 89.000 | 19.536 | 1.042 |
| 3.000 | 6.000 | 86.000 | 29.759 | 3.125 |
| 4.000 | 6.000 | 90.000 | 35.824 | 4.715 |
| 5.000 | 6.000 | 87.000 | 46.218 | 9.838 |
| 6.000 | 6.000 | 89.000 | 58.078 | 14.172 |
| 7.000 | 6.000 | 87.000 | 74.060 | 23.847 |
| 8.000 | 6.000 | 89.000 | 77.144 | 25.820 |
| 9.000 | 6.000 | 86.000 | 87.856 | 41.856 |
| 10.000 | 6.000 | 92.000 | 92.521 | 67.505 |

## Joint expression across detected-gene deciles

| decile | n_samples | total_cells | mean_sample_both_ge5_pct | mean_sample_both_ge10_pct |
| --- | --- | --- | --- | --- |
| 1.000 | 6.000 | 92.000 | 8.840 | 0.980 |
| 2.000 | 6.000 | 89.000 | 23.815 | 0.000 |
| 3.000 | 6.000 | 86.000 | 24.981 | 4.167 |
| 4.000 | 6.000 | 90.000 | 41.043 | 5.696 |
| 5.000 | 6.000 | 87.000 | 47.060 | 10.078 |
| 6.000 | 6.000 | 89.000 | 55.064 | 13.575 |
| 7.000 | 6.000 | 87.000 | 69.468 | 22.736 |
| 8.000 | 6.000 | 89.000 | 81.296 | 25.622 |
| 9.000 | 6.000 | 86.000 | 83.579 | 42.972 |
| 10.000 | 6.000 | 92.000 | 96.337 | 66.444 |

## Complexity-group summaries

| stratification | complexity_group | n_samples | total_cells | mean_both_ge5_pct | median_both_ge5_pct | mean_both_ge10_pct | median_both_ge10_pct | mean_endocrine_only_ge5_pct | mean_exocrine_only_ge5_pct | mean_neither_ge5_pct | mean_erythroid_supported_pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| detected_genes | High | 6 | 267 | 87.168 | 88.614 | 45.187 | 42.020 | 1.486 | 9.262 | 2.084 | 98.383 |
| detected_genes | Intermediate | 6 | 353 | 52.994 | 56.203 | 12.913 | 11.513 | 7.635 | 28.830 | 10.540 | 97.800 |
| detected_genes | Low | 6 | 267 | 18.877 | 14.791 | 1.701 | 0.000 | 8.772 | 35.030 | 37.321 | 96.941 |
| total_umi | High | 6 | 267 | 85.814 | 85.620 | 45.353 | 42.020 | 2.095 | 9.738 | 2.353 | 98.383 |
| total_umi | Intermediate | 6 | 353 | 53.443 | 57.519 | 13.042 | 12.829 | 6.582 | 28.637 | 11.338 | 97.965 |
| total_umi | Low | 6 | 267 | 19.634 | 17.423 | 1.361 | 0.000 | 9.512 | 34.848 | 36.006 | 96.722 |

## Gene-pair expression across complexity groups

The table below reports the mean sample-level percentage of erythroblasts with at least 5 UMIs for both genes.

| stratification | complexity_group | endocrine_gene | exocrine_gene | n_samples | mean_sample_pct_both_ge5 |
| --- | --- | --- | --- | --- | --- |
| detected_genes | High | GCG | AMY2A | 6 | 0.000 |
| detected_genes | High | GCG | CPA1 | 6 | 13.427 |
| detected_genes | High | GCG | CTRB1 | 6 | 7.726 |
| detected_genes | High | GCG | PRSS1 | 6 | 9.688 |
| detected_genes | High | INS | AMY2A | 6 | 0.000 |
| detected_genes | High | INS | CPA1 | 6 | 40.131 |
| detected_genes | High | INS | CTRB1 | 6 | 20.841 |
| detected_genes | High | INS | PRSS1 | 6 | 29.463 |
| detected_genes | High | PPY | AMY2A | 6 | 0.000 |
| detected_genes | High | PPY | CPA1 | 6 | 0.000 |
| detected_genes | High | PPY | CTRB1 | 6 | 0.000 |
| detected_genes | High | PPY | PRSS1 | 6 | 0.000 |
| detected_genes | High | SST | AMY2A | 6 | 0.000 |
| detected_genes | High | SST | CPA1 | 6 | 35.242 |
| detected_genes | High | SST | CTRB1 | 6 | 17.864 |
| detected_genes | High | SST | PRSS1 | 6 | 22.181 |
| detected_genes | Intermediate | GCG | AMY2A | 6 | 0.000 |
| detected_genes | Intermediate | GCG | CPA1 | 6 | 2.853 |
| detected_genes | Intermediate | GCG | CTRB1 | 6 | 0.694 |
| detected_genes | Intermediate | GCG | PRSS1 | 6 | 1.199 |
| detected_genes | Intermediate | INS | AMY2A | 6 | 0.000 |
| detected_genes | Intermediate | INS | CPA1 | 6 | 12.686 |
| detected_genes | Intermediate | INS | CTRB1 | 6 | 1.986 |
| detected_genes | Intermediate | INS | PRSS1 | 6 | 5.551 |
| detected_genes | Intermediate | PPY | AMY2A | 6 | 0.000 |
| detected_genes | Intermediate | PPY | CPA1 | 6 | 0.000 |
| detected_genes | Intermediate | PPY | CTRB1 | 6 | 0.000 |
| detected_genes | Intermediate | PPY | PRSS1 | 6 | 0.000 |
| detected_genes | Intermediate | SST | AMY2A | 6 | 0.000 |
| detected_genes | Intermediate | SST | CPA1 | 6 | 13.902 |
| detected_genes | Intermediate | SST | CTRB1 | 6 | 2.786 |
| detected_genes | Intermediate | SST | PRSS1 | 6 | 4.562 |
| detected_genes | Low | GCG | AMY2A | 6 | 0.000 |
| detected_genes | Low | GCG | CPA1 | 6 | 1.557 |
| detected_genes | Low | GCG | CTRB1 | 6 | 0.000 |
| detected_genes | Low | GCG | PRSS1 | 6 | 0.000 |
| detected_genes | Low | INS | AMY2A | 6 | 0.000 |
| detected_genes | Low | INS | CPA1 | 6 | 2.637 |
| detected_genes | Low | INS | CTRB1 | 6 | 0.000 |
| detected_genes | Low | INS | PRSS1 | 6 | 0.340 |
| detected_genes | Low | PPY | AMY2A | 6 | 0.000 |
| detected_genes | Low | PPY | CPA1 | 6 | 0.000 |
| detected_genes | Low | PPY | CTRB1 | 6 | 0.000 |
| detected_genes | Low | PPY | PRSS1 | 6 | 0.000 |
| detected_genes | Low | SST | AMY2A | 6 | 0.000 |
| detected_genes | Low | SST | CPA1 | 6 | 2.117 |
| detected_genes | Low | SST | CTRB1 | 6 | 0.000 |
| detected_genes | Low | SST | PRSS1 | 6 | 0.269 |
| total_umi | High | GCG | AMY2A | 6 | 0.000 |
| total_umi | High | GCG | CPA1 | 6 | 12.973 |
| total_umi | High | GCG | CTRB1 | 6 | 7.726 |
| total_umi | High | GCG | PRSS1 | 6 | 9.809 |
| total_umi | High | INS | AMY2A | 6 | 0.000 |
| total_umi | High | INS | CPA1 | 6 | 38.252 |
| total_umi | High | INS | CTRB1 | 6 | 20.501 |
| total_umi | High | INS | PRSS1 | 6 | 28.060 |
| total_umi | High | PPY | AMY2A | 6 | 0.000 |
| total_umi | High | PPY | CPA1 | 6 | 0.000 |
| total_umi | High | PPY | CTRB1 | 6 | 0.000 |
| total_umi | High | PPY | PRSS1 | 6 | 0.000 |
| total_umi | High | SST | AMY2A | 6 | 0.000 |
| total_umi | High | SST | CPA1 | 6 | 35.105 |
| total_umi | High | SST | CTRB1 | 6 | 17.864 |
| total_umi | High | SST | PRSS1 | 6 | 21.962 |
| total_umi | Intermediate | GCG | AMY2A | 6 | 0.000 |
| total_umi | Intermediate | GCG | CPA1 | 6 | 3.204 |
| total_umi | Intermediate | GCG | CTRB1 | 6 | 0.694 |
| total_umi | Intermediate | GCG | PRSS1 | 6 | 0.859 |
| total_umi | Intermediate | INS | AMY2A | 6 | 0.000 |
| total_umi | Intermediate | INS | CPA1 | 6 | 14.106 |
| total_umi | Intermediate | INS | CTRB1 | 6 | 2.238 |
| total_umi | Intermediate | INS | PRSS1 | 6 | 6.610 |
| total_umi | Intermediate | PPY | AMY2A | 6 | 0.000 |
| total_umi | Intermediate | PPY | CPA1 | 6 | 0.000 |
| total_umi | Intermediate | PPY | CTRB1 | 6 | 0.000 |
| total_umi | Intermediate | PPY | PRSS1 | 6 | 0.000 |
| total_umi | Intermediate | SST | AMY2A | 6 | 0.000 |
| total_umi | Intermediate | SST | CPA1 | 6 | 14.287 |
| total_umi | Intermediate | SST | CTRB1 | 6 | 2.786 |
| total_umi | Intermediate | SST | PRSS1 | 6 | 4.727 |
| total_umi | Low | GCG | AMY2A | 6 | 0.000 |
| total_umi | Low | GCG | CPA1 | 6 | 1.557 |
| total_umi | Low | GCG | CTRB1 | 6 | 0.000 |
| total_umi | Low | GCG | PRSS1 | 6 | 0.340 |
| total_umi | Low | INS | AMY2A | 6 | 0.000 |
| total_umi | Low | INS | CPA1 | 6 | 2.637 |
| total_umi | Low | INS | CTRB1 | 6 | 0.000 |
| total_umi | Low | INS | PRSS1 | 6 | 0.340 |
| total_umi | Low | PPY | AMY2A | 6 | 0.000 |
| total_umi | Low | PPY | CPA1 | 6 | 0.000 |
| total_umi | Low | PPY | CTRB1 | 6 | 0.000 |
| total_umi | Low | PPY | PRSS1 | 6 | 0.000 |
| total_umi | Low | SST | AMY2A | 6 | 0.000 |
| total_umi | Low | SST | CPA1 | 6 | 1.777 |
| total_umi | Low | SST | CTRB1 | 6 | 0.000 |
| total_umi | Low | SST | PRSS1 | 6 | 0.269 |

## Within-sample associations

| geo_sample | ucsc_sample | stratification | threshold_umi | spearman_rho | n_cells |
| --- | --- | --- | --- | --- | --- |
| GSM7221604 | S1 | total_umi | 5 | 0.615 | 106 |
| GSM7221604 | S1 | total_umi | 10 | 0.571 | 106 |
| GSM7221604 | S1 | detected_genes | 5 | 0.608 | 106 |
| GSM7221604 | S1 | detected_genes | 10 | 0.561 | 106 |
| GSM7221605 | S2 | total_umi | 5 | 0.554 | 206 |
| GSM7221605 | S2 | total_umi | 10 | 0.505 | 206 |
| GSM7221605 | S2 | detected_genes | 5 | 0.547 | 206 |
| GSM7221605 | S2 | detected_genes | 10 | 0.509 | 206 |
| GSM7221606 | S3 | total_umi | 5 | 0.545 | 62 |
| GSM7221606 | S3 | total_umi | 10 | 0.454 | 62 |
| GSM7221606 | S3 | detected_genes | 5 | 0.561 | 62 |
| GSM7221606 | S3 | detected_genes | 10 | 0.454 | 62 |
| GSM7221607 | S4 | total_umi | 5 | 0.677 | 96 |
| GSM7221607 | S4 | total_umi | 10 | 0.462 | 96 |
| GSM7221607 | S4 | detected_genes | 5 | 0.670 | 96 |
| GSM7221607 | S4 | detected_genes | 10 | 0.485 | 96 |
| GSM7221608 | S5 | total_umi | 5 | 0.565 | 253 |
| GSM7221608 | S5 | total_umi | 10 | 0.470 | 253 |
| GSM7221608 | S5 | detected_genes | 5 | 0.555 | 253 |
| GSM7221608 | S5 | detected_genes | 10 | 0.465 | 253 |
| GSM7221609 | S6 | total_umi | 5 | 0.432 | 164 |
| GSM7221609 | S6 | total_umi | 10 | 0.432 | 164 |
| GSM7221609 | S6 | detected_genes | 5 | 0.430 | 164 |
| GSM7221609 | S6 | detected_genes | 10 | 0.422 | 164 |

## Sample-specific complexity-group results

| stratification | geo_sample | ucsc_sample | PCW | complexity_group | n_cells | median_library_size | median_detected_genes | median_endocrine_umi | median_exocrine_umi | pct_erythroid_supported | both_ge5_pct | endocrine_only_ge5_pct | exocrine_only_ge5_pct | neither_ge5_pct | both_ge10_pct | endocrine_only_ge10_pct | exocrine_only_ge10_pct | neither_ge10_pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| total_umi | GSM7221604 | S1 | 14.000 | High | 32 | 15594.000 | 4997.000 | 11.000 | 35.500 | 96.875 | 93.750 | 0.000 | 3.125 | 3.125 | 56.250 | 3.125 | 34.375 | 6.250 |
| total_umi | GSM7221604 | S1 | 14.000 | Intermediate | 42 | 5919.000 | 2638.000 | 6.000 | 9.000 | 100.000 | 57.143 | 9.524 | 26.190 | 7.143 | 21.429 | 11.905 | 26.190 | 40.476 |
| total_umi | GSM7221604 | S1 | 14.000 | Low | 32 | 1376.500 | 766.000 | 4.000 | 4.000 | 100.000 | 25.000 | 15.625 | 18.750 | 40.625 | 0.000 | 9.375 | 3.125 | 87.500 |
| total_umi | GSM7221605 | S2 | 14.000 | High | 62 | 11586.500 | 4509.500 | 9.000 | 33.000 | 100.000 | 72.581 | 0.000 | 17.742 | 9.677 | 41.935 | 1.613 | 35.484 | 20.968 |
| total_umi | GSM7221605 | S2 | 14.000 | Intermediate | 82 | 3660.000 | 1982.500 | 3.000 | 7.000 | 97.561 | 28.049 | 4.878 | 43.902 | 23.171 | 2.439 | 0.000 | 34.146 | 63.415 |
| total_umi | GSM7221605 | S2 | 14.000 | Low | 62 | 915.500 | 524.000 | 2.000 | 5.000 | 98.387 | 8.065 | 1.613 | 45.161 | 45.161 | 0.000 | 0.000 | 11.290 | 88.710 |
| total_umi | GSM7221606 | S3 | 16.000 | High | 19 | 13458.000 | 4251.000 | 10.000 | 19.000 | 94.737 | 84.211 | 10.526 | 5.263 | 0.000 | 42.105 | 15.789 | 21.053 | 21.053 |
| total_umi | GSM7221606 | S3 | 16.000 | Intermediate | 24 | 4378.500 | 2123.000 | 6.500 | 8.000 | 95.833 | 70.833 | 12.500 | 12.500 | 4.167 | 12.500 | 4.167 | 20.833 | 62.500 |
| total_umi | GSM7221606 | S3 | 16.000 | Low | 19 | 1304.000 | 727.000 | 3.000 | 4.000 | 94.737 | 21.053 | 21.053 | 26.316 | 31.579 | 0.000 | 0.000 | 0.000 | 100.000 |
| total_umi | GSM7221607 | S4 | 16.000 | High | 29 | 19762.000 | 5269.000 | 9.000 | 28.000 | 100.000 | 93.103 | 0.000 | 6.897 | 0.000 | 34.483 | 3.448 | 58.621 | 3.448 |
| total_umi | GSM7221607 | S4 | 16.000 | Intermediate | 38 | 7642.500 | 3358.500 | 6.000 | 10.000 | 97.368 | 57.895 | 2.632 | 26.316 | 13.158 | 13.158 | 5.263 | 36.842 | 44.737 |
| total_umi | GSM7221607 | S4 | 16.000 | Low | 29 | 1511.000 | 914.000 | 3.000 | 6.000 | 96.552 | 13.793 | 3.448 | 44.828 | 37.931 | 0.000 | 0.000 | 24.138 | 75.862 |
| total_umi | GSM7221608 | S5 | 18.000 | High | 76 | 11298.500 | 4233.000 | 9.000 | 21.000 | 98.684 | 85.526 | 0.000 | 13.158 | 1.316 | 38.158 | 2.632 | 47.368 | 11.842 |
| total_umi | GSM7221608 | S5 | 18.000 | Intermediate | 101 | 3515.000 | 1839.000 | 4.000 | 7.000 | 97.030 | 41.584 | 6.931 | 35.644 | 15.842 | 2.970 | 1.980 | 27.723 | 67.327 |
| total_umi | GSM7221608 | S5 | 18.000 | Low | 76 | 1181.000 | 677.000 | 3.000 | 5.000 | 94.737 | 13.158 | 9.211 | 43.421 | 34.211 | 0.000 | 1.316 | 7.895 | 90.789 |
| total_umi | GSM7221609 | S6 | 18.000 | High | 49 | 15569.000 | 5092.000 | 12.000 | 40.000 | 100.000 | 85.714 | 2.041 | 12.245 | 0.000 | 59.184 | 0.000 | 36.735 | 4.082 |
| total_umi | GSM7221609 | S6 | 18.000 | Intermediate | 66 | 6241.000 | 2919.000 | 7.000 | 13.000 | 100.000 | 65.152 | 3.030 | 27.273 | 4.545 | 25.758 | 4.545 | 42.424 | 27.273 |
| total_umi | GSM7221609 | S6 | 18.000 | Low | 49 | 1758.000 | 997.000 | 4.000 | 5.000 | 95.918 | 36.735 | 6.122 | 30.612 | 26.531 | 8.163 | 2.041 | 8.163 | 81.633 |
| detected_genes | GSM7221604 | S1 | 14.000 | High | 32 | 15594.000 | 4997.000 | 11.000 | 39.000 | 96.875 | 93.750 | 0.000 | 3.125 | 3.125 | 53.125 | 3.125 | 37.500 | 6.250 |
| detected_genes | GSM7221604 | S1 | 14.000 | Intermediate | 42 | 5919.000 | 2638.000 | 6.000 | 9.000 | 100.000 | 57.143 | 11.905 | 26.190 | 4.762 | 23.810 | 14.286 | 23.810 | 38.095 |
| detected_genes | GSM7221604 | S1 | 14.000 | Low | 32 | 1376.500 | 766.000 | 4.000 | 4.000 | 100.000 | 25.000 | 12.500 | 18.750 | 43.750 | 0.000 | 6.250 | 3.125 | 90.625 |
| detected_genes | GSM7221605 | S2 | 14.000 | High | 62 | 11586.500 | 4509.500 | 9.000 | 33.000 | 100.000 | 72.581 | 1.613 | 17.742 | 8.065 | 41.935 | 1.613 | 37.097 | 19.355 |
| detected_genes | GSM7221605 | S2 | 14.000 | Intermediate | 82 | 3660.000 | 1982.500 | 3.000 | 7.000 | 97.561 | 28.049 | 3.659 | 43.902 | 24.390 | 2.439 | 0.000 | 32.927 | 64.634 |
| detected_genes | GSM7221605 | S2 | 14.000 | Low | 62 | 915.500 | 524.000 | 2.000 | 5.000 | 98.387 | 8.065 | 1.613 | 45.161 | 45.161 | 0.000 | 0.000 | 11.290 | 88.710 |
| detected_genes | GSM7221606 | S3 | 16.000 | High | 19 | 13458.000 | 4251.000 | 10.000 | 19.000 | 94.737 | 89.474 | 5.263 | 5.263 | 0.000 | 42.105 | 15.789 | 21.053 | 21.053 |
| detected_genes | GSM7221606 | S3 | 16.000 | Intermediate | 24 | 4378.500 | 2123.000 | 6.500 | 8.000 | 95.833 | 70.833 | 16.667 | 8.333 | 4.167 | 12.500 | 4.167 | 20.833 | 62.500 |
| detected_genes | GSM7221606 | S3 | 16.000 | Low | 19 | 1304.000 | 727.000 | 3.000 | 4.000 | 94.737 | 15.789 | 21.053 | 31.579 | 31.579 | 0.000 | 0.000 | 0.000 | 100.000 |
| detected_genes | GSM7221607 | S4 | 16.000 | High | 29 | 19762.000 | 5269.000 | 9.000 | 28.000 | 100.000 | 96.552 | 0.000 | 3.448 | 0.000 | 37.931 | 6.897 | 51.724 | 3.448 |
| detected_genes | GSM7221607 | S4 | 16.000 | Intermediate | 38 | 7642.500 | 3358.500 | 5.000 | 11.000 | 97.368 | 55.263 | 2.632 | 31.579 | 10.526 | 10.526 | 2.632 | 44.737 | 42.105 |
| detected_genes | GSM7221607 | S4 | 16.000 | Low | 29 | 1511.000 | 914.000 | 3.000 | 6.000 | 96.552 | 13.793 | 3.448 | 41.379 | 41.379 | 0.000 | 0.000 | 20.690 | 79.310 |
| detected_genes | GSM7221608 | S5 | 18.000 | High | 76 | 11298.500 | 4233.000 | 8.000 | 21.000 | 98.684 | 82.895 | 0.000 | 15.789 | 1.316 | 36.842 | 2.632 | 51.316 | 9.211 |
| detected_genes | GSM7221608 | S5 | 18.000 | Intermediate | 101 | 3515.000 | 1839.000 | 5.000 | 7.000 | 96.040 | 44.554 | 7.921 | 32.673 | 14.851 | 3.960 | 1.980 | 26.733 | 67.327 |
| detected_genes | GSM7221608 | S5 | 18.000 | Low | 76 | 1181.000 | 677.000 | 3.000 | 5.000 | 96.053 | 11.842 | 7.895 | 44.737 | 35.526 | 0.000 | 1.316 | 5.263 | 93.421 |
| detected_genes | GSM7221609 | S6 | 18.000 | High | 49 | 15569.000 | 5092.000 | 12.000 | 35.000 | 100.000 | 87.755 | 2.041 | 10.204 | 0.000 | 59.184 | 0.000 | 36.735 | 4.082 |
| detected_genes | GSM7221609 | S6 | 18.000 | Intermediate | 66 | 6241.000 | 2919.000 | 6.000 | 13.000 | 100.000 | 62.121 | 3.030 | 30.303 | 4.545 | 24.242 | 4.545 | 42.424 | 28.788 |
| detected_genes | GSM7221609 | S6 | 18.000 | Low | 49 | 1758.000 | 997.000 | 4.000 | 6.000 | 95.918 | 38.776 | 6.122 | 28.571 | 26.531 | 10.204 | 2.041 | 8.163 | 79.592 |

## Interpretation and limitations

- Within-sample deciles reduce confounding from differences in sequencing depth between GEO samples, but they do not remove all technical or biological differences.
- Total UMI count is not fully independent of pancreatic UMI counts because pancreatic transcripts contribute to total UMI count.
- Detected-gene count provides a complementary measure of library complexity, but it is also influenced by sequencing depth and transcript abundance.
- Deciles contain relatively small numbers of cells within each sample. Sample-level consistency is therefore important when interpreting the results.
- The mean across samples gives each sample equal weight. It is not the same as pooling all cells and calculating one overall percentage.
- Gene-pair co-detection does not prove coordinated biological expression, contamination or multiplets.
- The six samples are the relevant sample-level units. Individual cells and deciles must not be treated as independent biological replicates.

## Figures

19. Joint expression across within-sample total UMI deciles.
20. Joint expression across within-sample detected-gene deciles.
21. Individual endocrine-exocrine gene-pair expression across low, intermediate and high complexity groups.
22. Erythroid support across total UMI deciles.

## Output directories

Results: `results/pancreatic_signal_diagnostics/depth_stratified_expression`

Figures: `figures/pancreatic_signal_diagnostics/depth_stratified_expression`

## Overall conclusion

This analysis describes how joint pancreatic transcript detection varies across within-sample cellular complexity ranges. Persistence of a signal in lower-complexity cells would show that the pattern is not restricted to the highest-complexity group, but would not by itself establish its biological origin. The results must be interpreted alongside sample consistency, gene-level patterns and the limitations of the available data.
