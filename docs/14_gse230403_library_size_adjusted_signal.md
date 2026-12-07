# Library-size-adjusted pancreatic marker signal in GSE230403

## Aim

This analysis examines whether the unexpected pancreatic marker signal
observed in annotated erythroblasts persists after accounting for differences
in total observed UMIs.

## Normalisation

For each gene and cell:

`normalised expression = gene UMIs / total cell UMIs * 10,000`

Module expression is calculated by summing the normalised expression of the
genes in that module. Shared genes in separate modules are counted in each
module, but are counted only once in the combined pancreatic panel.

Normalisation accounts for differences in total library size in a simple
descriptive way. It does not correct ambient RNA, remove multiplets, or
establish cell identity.

## Erythroblast gene-level results

| Celltype | gene | n_cells | pct_positive | pct_ge5_raw_umi | pct_ge10_raw_umi | median_raw_umi | median_normalised_per_10k_all_cells | mean_normalised_per_10k_all_cells | median_normalised_per_10k_positive_cells |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Erythroblast | CPA1 | 887 | 97.294 | 59.526 | 32.920 | 6.000 | 15.810 | 22.918 | 16.407 |
| Erythroblast | TFRC | 887 | 92.897 | 60.767 | 34.160 | 6.000 | 14.051 | 19.128 | 14.942 |
| Erythroblast | SLC4A1 | 887 | 89.853 | 57.384 | 24.464 | 5.000 | 11.412 | 19.452 | 14.014 |
| Erythroblast | HBA2 | 887 | 90.981 | 53.664 | 29.876 | 5.000 | 9.908 | 49.563 | 11.655 |
| Erythroblast | HBA1 | 887 | 92.559 | 51.409 | 27.057 | 5.000 | 9.579 | 43.658 | 11.344 |
| Erythroblast | PRSS1 | 887 | 79.594 | 25.479 | 10.598 | 2.000 | 4.532 | 7.638 | 6.276 |
| Erythroblast | ALAS2 | 887 | 79.369 | 20.631 | 4.397 | 2.000 | 4.292 | 7.163 | 5.816 |
| Erythroblast | INS | 887 | 81.962 | 20.519 | 4.735 | 2.000 | 3.807 | 7.098 | 5.227 |
| Erythroblast | GYPA | 887 | 74.634 | 23.563 | 6.426 | 2.000 | 3.675 | 6.746 | 6.129 |
| Erythroblast | GYPB | 887 | 74.746 | 23.224 | 3.720 | 2.000 | 3.630 | 6.972 | 5.979 |
| Erythroblast | SST | 887 | 76.212 | 15.107 | 2.255 | 2.000 | 2.838 | 5.805 | 4.343 |
| Erythroblast | CTRB1 | 887 | 57.046 | 12.627 | 3.833 | 1.000 | 1.286 | 3.059 | 3.696 |
| Erythroblast | GCG | 887 | 61.443 | 5.524 | 1.466 | 1.000 | 1.279 | 3.694 | 3.254 |
| Erythroblast | REG1A | 887 | 53.664 | 11.161 | 6.539 | 1.000 | 0.722 | 3.316 | 3.775 |
| Erythroblast | HBB | 887 | 50.733 | 10.485 | 3.382 | 1.000 | 0.501 | 6.376 | 4.992 |
| Erythroblast | AHSP | 887 | 40.586 | 3.833 | 0.676 | 0.000 | 0.000 | 2.620 | 2.606 |
| Erythroblast | HBG1 | 887 | 10.259 | 0.113 | 0.000 | 0.000 | 0.000 | 0.484 | 2.271 |
| Erythroblast | HBG2 | 887 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |  |
| Erythroblast | CA1 | 887 | 6.426 | 0.000 | 0.000 | 0.000 | 0.000 | 0.097 | 0.897 |
| Erythroblast | BPGM | 887 | 29.538 | 0.225 | 0.000 | 0.000 | 0.000 | 1.588 | 2.695 |
| Erythroblast | EPOR | 887 | 48.591 | 4.397 | 0.113 | 0.000 | 0.000 | 1.797 | 2.510 |
| Erythroblast | KLF1 | 887 | 44.081 | 1.015 | 0.113 | 0.000 | 0.000 | 1.809 | 2.352 |
| Erythroblast | PPY | 887 | 0.113 | 0.000 | 0.000 | 0.000 | 0.000 | 0.004 | 3.957 |
| Erythroblast | AMY2A | 887 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |  |
| Erythroblast | PDX1 | 887 | 7.666 | 0.000 | 0.000 | 0.000 | 0.000 | 0.086 | 0.807 |
| Erythroblast | NKX6-1 | 887 | 4.284 | 0.000 | 0.000 | 0.000 | 0.000 | 0.070 | 0.780 |
| Erythroblast | NKX2-2 | 887 | 2.142 | 0.000 | 0.000 | 0.000 | 0.000 | 0.034 | 0.807 |
| Erythroblast | NEUROG3 | 887 | 0.113 | 0.000 | 0.000 | 0.000 | 0.000 | 0.002 | 1.331 |
| Erythroblast | FOXA2 | 887 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |  |
| Erythroblast | GATA6 | 887 | 29.538 | 2.255 | 0.113 | 0.000 | 0.000 | 0.666 | 1.519 |
| Erythroblast | HNF1B | 887 | 13.529 | 0.676 | 0.113 | 0.000 | 0.000 | 0.270 | 1.181 |
| Erythroblast | EPCAM | 887 | 21.082 | 0.451 | 0.000 | 0.000 | 0.000 | 0.427 | 1.258 |
| Erythroblast | KRT19 | 887 | 6.539 | 0.000 | 0.000 | 0.000 | 0.000 | 0.108 | 1.029 |
| Erythroblast | SOX9 | 887 | 11.048 | 0.225 | 0.000 | 0.000 | 0.000 | 0.207 | 1.123 |

## Erythroblast module-level results

| Celltype | module | n_cells | pct_module_ge5_raw_umi | pct_module_ge10_raw_umi | median_module_raw_umi | median_module_per_10k | mean_module_per_10k | median_module_per_10k_positive |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Erythroblast | endocrine | 887 | 55.242 | 21.308 | 5.000 | 10.383 | 16.601 | 11.143 |
| Erythroblast | exocrine | 887 | 82.074 | 49.605 | 9.000 | 27.195 | 36.932 | 27.337 |
| Erythroblast | progenitor | 887 | 9.132 | 0.789 | 0.000 | 0.000 | 1.554 | 2.643 |
| Erythroblast | ductal | 887 | 4.059 | 0.451 | 0.000 | 0.000 | 1.012 | 1.903 |

## Erythroblast sample-level results

| geo_sample | n_erythroblasts | median_total_umi | median_erythroid_per_10k | median_pancreatic_per_10k | mean_pancreatic_per_10k | endocrine_median_per_10k | endocrine_mean_per_10k | exocrine_median_per_10k | exocrine_mean_per_10k | progenitor_median_per_10k | progenitor_mean_per_10k | ductal_median_per_10k | ductal_mean_per_10k | CPA1_median_per_10k | CPA1_pct_ge5_raw | PRSS1_median_per_10k | PRSS1_pct_ge5_raw | INS_median_per_10k | INS_pct_ge5_raw | GCG_median_per_10k | GCG_pct_ge5_raw | SST_median_per_10k | SST_pct_ge5_raw |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSM7221604 | 106 | 5919.000 | 107.205 | 41.133 | 51.131 | 9.509 | 15.857 | 23.657 | 33.528 | 0.000 | 1.323 | 0.000 | 1.121 | 17.353 | 65.094 | 1.458 | 13.208 | 4.269 | 24.528 | 0.761 | 3.774 | 4.453 | 29.245 |
| GSM7221605 | 206 | 3660.000 | 78.704 | 48.839 | 61.129 | 8.863 | 15.769 | 31.615 | 42.905 | 0.000 | 1.908 | 0.000 | 1.431 | 14.529 | 48.058 | 7.938 | 31.068 | 4.471 | 20.874 | 0.000 | 0.971 | 1.863 | 9.223 |
| GSM7221606 | 62 | 4378.500 | 93.840 | 44.968 | 55.535 | 15.104 | 22.278 | 21.502 | 31.171 | 0.000 | 1.713 | 0.000 | 1.168 | 15.746 | 59.677 | 1.011 | 14.516 | 1.517 | 4.839 | 3.210 | 11.290 | 7.317 | 33.871 |
| GSM7221607 | 96 | 7642.500 | 66.792 | 34.424 | 46.139 | 6.692 | 11.533 | 22.400 | 32.365 | 0.868 | 1.982 | 0.000 | 1.029 | 11.366 | 63.542 | 4.903 | 36.458 | 3.465 | 28.125 | 0.649 | 3.125 | 1.596 | 10.417 |
| GSM7221608 | 253 | 3515.000 | 99.174 | 45.540 | 54.398 | 12.381 | 17.850 | 26.674 | 35.202 | 0.000 | 1.212 | 0.000 | 0.642 | 15.540 | 52.964 | 4.713 | 21.344 | 4.112 | 14.625 | 2.554 | 6.324 | 2.775 | 9.486 |
| GSM7221609 | 164 | 6241.000 | 62.760 | 46.852 | 57.888 | 11.171 | 17.023 | 30.186 | 39.146 | 0.000 | 1.474 | 0.000 | 0.915 | 21.418 | 78.049 | 3.982 | 30.488 | 4.068 | 28.049 | 2.274 | 10.366 | 3.209 | 17.683 |

## Correlation with total UMI count

| Celltype | module | n_cells | spearman_rho_log10_total_umi_vs_normalised_module | p_value |
| --- | --- | --- | --- | --- |
| Erythroblast | endocrine | 887 | -0.486 | 0.000 |
| Erythroblast | exocrine | 887 | -0.320 | 0.000 |
| Erythroblast | progenitor | 887 | 0.453 | 0.000 |
| Erythroblast | ductal | 887 | 0.426 | 0.000 |

## Similar-library-size comparison

Cells were assigned to within-sample total-UMI deciles. Erythroblasts were
compared with all other annotated cell types within the same sample and
decile. Only strata containing both groups were retained.

| geo_sample | depth_bin | erythroblast_median_pancreatic_per_10k | other_median_pancreatic_per_10k | erythroblast_mean_pancreatic_per_10k | other_mean_pancreatic_per_10k | erythroblast_median_endocrine_per_10k | other_median_endocrine_per_10k | erythroblast_median_exocrine_per_10k | other_median_exocrine_per_10k | erythroblast_median_progenitor_per_10k | other_median_progenitor_per_10k | erythroblast_median_ductal_per_10k | other_median_ductal_per_10k |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSM7221604 | 1.000 | 64.103 | 37.083 | 62.986 | 53.455 | 24.679 | 11.933 | 32.723 | 18.983 | 0.000 | 0.000 | 0.000 | 0.000 |
| GSM7221604 | 2.000 | 41.201 | 32.396 | 41.533 | 52.940 | 17.657 | 6.729 | 14.364 | 17.329 | 0.000 | 2.877 | 0.000 | 0.000 |
| GSM7221604 | 3.000 | 34.096 | 35.371 | 64.649 | 62.730 | 8.084 | 7.358 | 14.535 | 18.777 | 0.000 | 2.567 | 0.000 | 0.000 |
| GSM7221604 | 4.000 | 23.082 | 33.252 | 27.523 | 59.939 | 5.770 | 6.238 | 14.266 | 16.702 | 0.000 | 2.264 | 0.000 | 0.000 |
| GSM7221604 | 5.000 | 31.839 | 32.374 | 31.839 | 58.514 | 7.475 | 5.948 | 22.487 | 15.602 | 1.876 | 1.988 | 1.876 | 1.797 |
| GSM7221604 | 6.000 | 32.067 | 34.788 | 39.590 | 58.888 | 8.218 | 5.212 | 12.199 | 18.787 | 0.000 | 3.181 | 0.000 | 1.603 |
| GSM7221604 | 7.000 | 41.158 | 35.786 | 44.874 | 60.010 | 8.210 | 5.340 | 15.932 | 18.377 | 1.369 | 2.832 | 0.000 | 1.421 |
| GSM7221604 | 8.000 | 33.951 | 35.383 | 57.896 | 61.274 | 13.532 | 4.921 | 23.505 | 18.855 | 1.128 | 2.486 | 0.000 | 1.240 |
| GSM7221604 | 9.000 | 32.787 | 40.021 | 35.714 | 62.862 | 9.091 | 4.953 | 19.286 | 20.683 | 2.113 | 2.812 | 0.964 | 1.074 |
| GSM7221604 | 10.000 | 40.966 | 41.245 | 45.258 | 59.973 | 5.742 | 5.005 | 25.680 | 22.992 | 2.130 | 2.821 | 1.566 | 1.494 |
| GSM7221605 | 1.000 | 71.942 | 56.234 | 95.559 | 69.281 | 19.763 | 11.682 | 49.407 | 37.530 | 0.000 | 0.000 | 0.000 | 0.000 |
| GSM7221605 | 2.000 | 43.648 | 47.927 | 56.358 | 58.171 | 14.126 | 8.711 | 20.432 | 31.220 | 0.000 | 0.000 | 0.000 | 0.000 |
| GSM7221605 | 3.000 | 44.885 | 41.739 | 41.908 | 57.933 | 15.435 | 6.729 | 25.107 | 26.640 | 0.000 | 2.996 | 0.000 | 0.000 |
| GSM7221605 | 4.000 | 27.495 | 39.360 | 37.449 | 53.083 | 7.823 | 5.623 | 21.996 | 25.203 | 0.000 | 2.568 | 0.000 | 0.000 |
| GSM7221605 | 5.000 | 39.819 | 38.232 | 50.674 | 49.992 | 5.352 | 4.850 | 29.438 | 22.538 | 1.037 | 2.246 | 2.089 | 0.000 |
| GSM7221605 | 6.000 | 30.252 | 38.850 | 38.208 | 53.200 | 5.963 | 5.378 | 18.206 | 24.717 | 1.783 | 1.943 | 0.872 | 0.000 |
| GSM7221605 | 7.000 | 34.173 | 39.445 | 41.063 | 52.470 | 7.466 | 4.619 | 23.350 | 26.214 | 2.315 | 1.732 | 0.000 | 1.535 |
| GSM7221605 | 8.000 | 21.229 | 43.820 | 26.022 | 57.201 | 4.635 | 4.381 | 11.485 | 29.358 | 2.144 | 2.592 | 0.000 | 1.265 |
| GSM7221605 | 9.000 | 46.116 | 49.065 | 44.169 | 61.833 | 7.834 | 4.326 | 35.202 | 33.538 | 0.916 | 2.332 | 0.946 | 1.084 |
| GSM7221605 | 10.000 | 41.091 | 48.076 | 45.575 | 61.548 | 5.812 | 4.342 | 29.187 | 32.848 | 1.948 | 2.563 | 1.044 | 1.428 |
| GSM7221606 | 1.000 | 62.745 | 48.347 | 64.286 | 76.059 | 27.523 | 18.269 | 35.185 | 24.150 | 0.000 | 0.000 | 0.000 | 0.000 |
| GSM7221606 | 2.000 | 34.291 | 36.009 | 35.823 | 47.367 | 18.574 | 11.561 | 20.225 | 18.055 | 0.000 | 2.187 | 0.000 | 0.000 |
| GSM7221606 | 5.000 | 32.150 | 31.134 | 30.524 | 46.137 | 7.327 | 8.470 | 18.833 | 13.577 | 4.850 | 1.517 | 1.427 | 1.348 |
| GSM7221606 | 6.000 | 123.911 | 27.911 | 123.911 | 43.810 | 42.281 | 7.642 | 77.657 | 12.297 | 1.324 | 2.390 | 3.973 | 1.214 |
| GSM7221606 | 7.000 | 20.459 | 29.997 | 20.459 | 47.169 | 6.457 | 7.427 | 13.463 | 12.078 | 0.000 | 2.238 | 0.539 | 1.097 |
| GSM7221606 | 8.000 | 16.378 | 30.874 | 24.243 | 52.878 | 5.172 | 7.004 | 10.344 | 11.601 | 0.860 | 2.602 | 0.000 | 0.983 |
| GSM7221606 | 9.000 | 34.895 | 31.696 | 67.197 | 51.326 | 7.544 | 6.585 | 14.860 | 12.866 | 1.899 | 2.360 | 0.761 | 1.313 |
| GSM7221606 | 10.000 | 17.929 | 36.108 | 17.180 | 56.255 | 5.452 | 6.177 | 7.935 | 12.843 | 1.677 | 2.476 | 1.259 | 1.236 |
| GSM7221607 | 1.000 | 75.614 | 52.799 | 78.369 | 73.113 | 26.473 | 15.250 | 50.336 | 32.343 | 0.000 | 0.000 | 0.000 | 0.000 |
| GSM7221607 | 2.000 | 36.530 | 35.045 | 44.692 | 43.266 | 6.705 | 10.393 | 27.218 | 20.638 | 0.000 | 0.000 | 0.000 | 0.000 |
| GSM7221607 | 3.000 | 23.110 | 31.646 | 36.770 | 45.737 | 12.730 | 8.850 | 14.441 | 18.083 | 0.000 | 2.256 | 0.000 | 0.000 |
| GSM7221607 | 4.000 | 23.081 | 29.612 | 32.942 | 46.095 | 6.293 | 6.334 | 19.916 | 16.488 | 0.000 | 1.932 | 0.000 | 0.000 |
| GSM7221607 | 5.000 | 19.934 | 26.684 | 25.569 | 41.353 | 4.953 | 6.231 | 12.746 | 14.453 | 0.000 | 1.659 | 0.000 | 0.000 |
| GSM7221607 | 6.000 | 25.513 | 26.989 | 24.624 | 44.993 | 9.829 | 5.245 | 12.874 | 14.593 | 2.037 | 2.554 | 0.000 | 1.297 |
| GSM7221607 | 7.000 | 26.116 | 27.056 | 38.288 | 44.467 | 6.736 | 4.728 | 18.993 | 13.928 | 1.187 | 2.307 | 0.000 | 1.136 |
| GSM7221607 | 8.000 | 22.551 | 29.671 | 30.724 | 48.075 | 6.689 | 4.254 | 12.818 | 15.886 | 2.839 | 2.100 | 1.851 | 0.994 |
| GSM7221607 | 9.000 | 30.498 | 32.345 | 40.103 | 49.501 | 6.015 | 4.061 | 21.084 | 16.752 | 2.022 | 2.485 | 0.852 | 0.882 |
| GSM7221607 | 10.000 | 33.572 | 36.170 | 40.632 | 56.444 | 4.138 | 3.906 | 21.071 | 20.575 | 1.508 | 2.606 | 0.546 | 1.276 |
| GSM7221608 | 1.000 | 68.860 | 62.651 | 80.562 | 82.818 | 25.690 | 20.935 | 44.843 | 36.603 | 0.000 | 0.000 | 0.000 | 0.000 |
| GSM7221608 | 2.000 | 40.274 | 39.262 | 46.598 | 49.032 | 16.077 | 10.530 | 24.971 | 22.480 | 0.000 | 0.000 | 0.000 | 0.000 |

## Interpretation

A reduction in the apparent erythroblast signal after normalisation would
suggest that library size contributes to the raw-count difference. Persistence
of the signal after normalisation would indicate that library size alone does
not explain it.

The within-sample depth-bin comparison provides an additional descriptive
check, but it is not a formal matched-cell experiment. The other-cell-type
group contains multiple biological populations with different expression
profiles.

Ambient RNA, multiplets, cell annotation, and biological expression remain
possible explanations. This analysis cannot distinguish these causes by
itself. Cells are nested within samples, so the six samples—not the individual
cells—remain the relevant independent units for sample-level inference.

## Output files

- `results/pancreatic_signal_diagnostics/library_size_adjusted_cell_metrics.tsv.gz`
- `results/pancreatic_signal_diagnostics/library_size_adjusted_gene_summary_by_celltype.tsv`
- `results/pancreatic_signal_diagnostics/library_size_adjusted_module_summary_by_celltype.tsv`
- `results/pancreatic_signal_diagnostics/erythroblast_library_adjusted_summary_by_sample.tsv`
- `results/pancreatic_signal_diagnostics/within_sample_library_depth_bin_summary.tsv`
- `results/pancreatic_signal_diagnostics/within_sample_depth_matched_erythroblast_comparison.tsv`
- `results/pancreatic_signal_diagnostics/library_size_module_correlations_by_celltype.tsv`
- Figures 8–11 in `figures/pancreatic_signal_diagnostics/`
