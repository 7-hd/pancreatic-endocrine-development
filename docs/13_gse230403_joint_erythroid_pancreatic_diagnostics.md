# Joint erythroid and pancreatic marker expression in GSE230403

## Aim

This analysis examines whether pancreatic marker expression in cells annotated
as erythroblasts is concentrated in a subset of individual cells or is more
widely distributed. It also asks whether cells with both erythroid and
pancreatic marker signal have unusual total UMI counts or detected-gene counts.

## Data and approach

The analysis uses the existing GSE230403 AnnData object:

`data/processed/GSE230403/GSE230403_annotated.h5ad`

Raw count values were read in batches from the backed AnnData matrix.
Duplicate feature rows sharing a gene symbol were summed for the selected
marker genes.

The erythroid panel contained 15 genes. The pancreatic panels
covered endocrine, exocrine, progenitor and ductal markers.

A cell was considered to have supporting erythroid signal for this diagnostic
when it had at least 5 erythroid-panel UMIs and at least 3 detected erythroid
genes. Pancreatic marker burden was separately examined at 5- and 10-UMI
thresholds.

These thresholds are operational screening criteria. They are not validated
cell-identity definitions and do not diagnose doublets.

## Erythroblast overview

- Number of annotated erythroblasts: 887
- Erythroblasts meeting the erythroid-support criterion: 97.86%
- Erythroblasts with at least 5 pancreatic-panel UMIs: 94.14%
- Erythroblasts with at least 10 pancreatic-panel UMIs: 73.06%
- Erythroblasts with erythroid support and at least 5 pancreatic-panel UMIs: 92.56%
- Erythroblasts with erythroid support and at least 10 pancreatic-panel UMIs: 71.70%

## Joint expression by annotated cell type

| Celltype | n_cells | erythroid_supported_pct | pancreatic_ge5_pct | pancreatic_ge10_pct | joint_ge5_pct | joint_ge10_pct | median_erythroid_umi | median_pancreatic_umi | median_total_umi | median_nFeature_RNA | median_erythroid_fraction | median_pancreatic_fraction | endocrine_ge5_pct | endocrine_ge10_pct | exocrine_ge5_pct | exocrine_ge10_pct | progenitor_ge5_pct | progenitor_ge10_pct | ductal_ge5_pct | ductal_ge10_pct |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Erythroblast | 887 | 97.858 | 94.138 | 73.055 | 92.559 | 71.702 | 38.000 | 16.000 | 4793.000 | 2423.000 | 0.008 | 0.004 | 55.242 | 21.308 | 82.074 | 49.605 | 9.132 | 0.789 | 4.059 | 0.451 |
| Phagocytic Macrophage | 137 | 8.759 | 93.431 | 67.883 | 8.759 | 8.759 | 1.000 | 13.000 | 8048.000 | 3214.000 | 0.000 | 0.002 | 54.015 | 17.518 | 80.292 | 39.416 | 7.299 | 1.460 | 4.380 | 0.000 |
|  | 3117 | 9.785 | 90.728 | 68.560 | 9.400 | 8.085 | 1.000 | 15.000 | 3277.000 |  | 0.000 | 0.006 | 46.391 | 19.121 | 75.457 | 48.348 | 10.298 | 2.085 | 3.850 | 0.995 |
| Stromal | 137 | 7.299 | 93.431 | 77.372 | 7.299 | 7.299 | 1.000 | 16.000 | 7251.000 | 3122.000 | 0.000 | 0.002 | 45.985 | 17.518 | 63.504 | 34.307 | 29.197 | 9.489 | 5.839 | 0.730 |
| Ducto-Acinar | 1206 | 6.799 | 100.000 | 99.254 | 6.799 | 6.799 | 1.000 | 57.000 | 11839.500 | 4376.500 | 0.000 | 0.005 | 70.066 | 30.763 | 99.337 | 95.688 | 53.483 | 16.335 | 36.318 | 6.551 |
| Beta | 1025 | 6.146 | 98.927 | 94.146 | 6.146 | 6.049 | 1.000 | 40.000 | 9180.000 | 3620.000 | 0.000 | 0.005 | 81.171 | 64.000 | 77.854 | 40.878 | 40.488 | 12.293 | 9.268 | 1.366 |
| Delta | 1603 | 5.739 | 99.938 | 99.626 | 5.739 | 5.739 | 1.000 | 93.000 | 8356.000 | 3388.000 | 0.000 | 0.011 | 99.189 | 97.941 | 79.226 | 39.177 | 14.598 | 2.807 | 6.488 | 0.811 |
| Mono-Macrophage | 1298 | 6.009 | 91.294 | 61.094 | 5.932 | 5.470 | 1.000 | 11.000 | 4920.000 | 2445.500 | 0.000 | 0.003 | 44.376 | 12.943 | 71.186 | 32.589 | 4.545 | 1.079 | 2.080 | 0.539 |
| Ductal ECM | 523 | 5.354 | 99.044 | 94.837 | 5.354 | 5.354 | 1.000 | 24.000 | 10817.000 | 4194.000 | 0.000 | 0.002 | 72.084 | 30.019 | 89.866 | 63.480 | 40.727 | 8.604 | 25.430 | 5.354 |
| Alpha | 2819 | 4.576 | 99.823 | 98.297 | 4.576 | 4.576 | 1.000 | 74.000 | 9200.000 | 3587.000 | 0.000 | 0.008 | 96.665 | 92.125 | 77.581 | 36.573 | 21.426 | 3.760 | 5.037 | 0.709 |
| Dendritic Cell | 138 | 4.348 | 93.478 | 60.145 | 4.348 | 3.623 | 1.000 | 11.000 | 7604.500 | 3126.500 | 0.000 | 0.002 | 42.754 | 10.870 | 73.913 | 34.783 | 4.348 | 0.725 | 0.725 | 0.000 |
| Neuron | 753 | 3.718 | 93.360 | 71.580 | 3.718 | 3.586 | 1.000 | 14.000 | 11175.000 | 3826.000 | 0.000 | 0.001 | 54.449 | 20.584 | 76.228 | 37.716 | 4.914 | 1.195 | 3.187 | 0.531 |
| B lymphocyte | 865 | 3.931 | 91.908 | 64.277 | 3.699 | 3.353 | 1.000 | 12.000 | 3554.000 | 1899.000 | 0.000 | 0.004 | 43.468 | 11.561 | 74.335 | 35.723 | 2.890 | 0.578 | 1.618 | 0.231 |
| Acinar Proliferating | 1939 | 3.352 | 99.226 | 95.668 | 3.352 | 3.352 | 1.000 | 40.000 | 8824.000 | 3610.000 | 0.000 | 0.005 | 47.447 | 13.873 | 96.493 | 87.416 | 21.919 | 4.332 | 5.467 | 0.464 |
| Endothelial | 1773 | 3.102 | 89.002 | 57.755 | 3.046 | 2.820 | 1.000 | 11.000 | 6398.000 | 2916.000 | 0.000 | 0.002 | 39.932 | 10.491 | 66.723 | 24.309 | 3.948 | 0.508 | 1.015 | 0.113 |
| T lymphocyte | 1850 | 2.757 | 87.405 | 54.703 | 2.703 | 2.432 | 1.000 | 10.000 | 4437.000 | 2356.500 | 0.000 | 0.002 | 37.081 | 10.378 | 65.676 | 27.243 | 4.108 | 0.432 | 1.676 | 0.216 |
| Ductal Proliferating | 956 | 2.406 | 98.536 | 85.356 | 2.406 | 2.406 | 1.000 | 18.000 | 7934.500 | 3496.000 | 0.000 | 0.002 | 51.569 | 16.946 | 78.556 | 42.364 | 35.565 | 8.787 | 26.255 | 3.661 |
| Mesenchyme Subtype 2 | 3532 | 2.548 | 92.101 | 61.806 | 2.520 | 2.322 | 0.000 | 11.000 | 4635.000 | 2264.000 | 0.000 | 0.003 | 44.111 | 12.259 | 70.810 | 30.521 | 3.284 | 0.453 | 0.934 | 0.028 |
| Endothelial Lymphatic | 1705 | 2.639 | 90.205 | 61.114 | 2.581 | 2.229 | 1.000 | 11.000 | 9510.000 | 3572.000 | 0.000 | 0.001 | 42.991 | 10.616 | 68.035 | 26.100 | 4.927 | 0.880 | 1.818 | 0.528 |
| Schwann | 1520 | 2.039 | 85.987 | 51.908 | 2.039 | 2.039 | 0.000 | 10.000 | 4197.000 | 2122.500 | 0.000 | 0.002 | 35.592 | 10.132 | 63.816 | 25.263 | 4.145 | 0.789 | 2.171 | 0.329 |
| Acinar Secretory | 5927 | 2.025 | 99.865 | 98.954 | 2.025 | 2.025 | 1.000 | 47.000 | 7030.000 | 3001.000 | 0.000 | 0.007 | 38.805 | 8.217 | 99.409 | 96.238 | 15.893 | 1.653 | 3.560 | 0.202 |
| Mesenchyme Proliferating | 647 | 1.700 | 92.890 | 62.906 | 1.700 | 1.700 | 1.000 | 11.000 | 7139.000 | 3122.000 | 0.000 | 0.002 | 46.677 | 7.883 | 69.088 | 24.420 | 3.864 | 1.236 | 1.855 | 0.000 |
| Ductal Maturing | 3313 | 1.539 | 97.887 | 82.855 | 1.539 | 1.509 | 1.000 | 16.000 | 6039.000 | 2787.000 | 0.000 | 0.003 | 42.016 | 9.508 | 76.879 | 32.840 | 32.478 | 5.886 | 25.596 | 4.347 |
| Acinar Progenitor | 4037 | 1.313 | 99.282 | 93.089 | 1.313 | 1.313 | 1.000 | 29.000 | 6752.000 | 2978.000 | 0.000 | 0.004 | 45.232 | 11.221 | 95.442 | 80.827 | 14.813 | 1.635 | 3.567 | 0.149 |
| Acinar Maturing | 5923 | 1.148 | 100.000 | 99.865 | 1.148 | 1.148 | 1.000 | 61.000 | 6690.000 | 2923.000 | 0.000 | 0.009 | 42.732 | 9.488 | 100.000 | 99.679 | 13.422 | 1.334 | 2.245 | 0.084 |
| Mesenchyme Subtype 4 | 872 | 1.147 | 89.679 | 53.211 | 1.147 | 1.147 | 0.000 | 10.000 | 4198.500 | 2176.500 | 0.000 | 0.003 | 37.844 | 6.651 | 63.991 | 24.083 | 6.078 | 1.032 | 1.261 | 0.229 |
| Pancreatic Progenitor | 2076 | 1.108 | 98.170 | 86.320 | 1.108 | 1.108 | 1.000 | 18.000 | 6291.000 | 2843.000 | 0.000 | 0.003 | 39.355 | 8.333 | 85.790 | 52.119 | 20.424 | 2.216 | 9.778 | 1.060 |
| Mesenchyme Subtype 1 | 10130 | 1.372 | 91.392 | 55.538 | 1.323 | 1.017 | 0.000 | 10.000 | 4908.500 | 2360.500 | 0.000 | 0.002 | 37.088 | 6.298 | 63.761 | 17.710 | 2.211 | 0.247 | 0.326 | 0.030 |
| Ductal Immature | 5121 | 1.015 | 96.407 | 77.973 | 1.015 | 0.976 | 0.000 | 15.000 | 5003.000 | 2510.000 | 0.000 | 0.003 | 41.613 | 8.963 | 72.349 | 27.827 | 26.421 | 4.413 | 20.992 | 2.890 |
| Acinar Immature | 9176 | 0.970 | 99.466 | 95.466 | 0.970 | 0.948 | 1.000 | 29.000 | 5487.500 | 2622.000 | 0.000 | 0.006 | 39.298 | 7.650 | 97.635 | 87.293 | 10.440 | 0.774 | 2.724 | 0.098 |
| Mesenchyme Subtype 3 | 1386 | 0.938 | 90.260 | 56.421 | 0.938 | 0.866 | 0.000 | 10.000 | 5395.000 | 2531.000 | 0.000 | 0.002 | 35.859 | 5.844 | 62.410 | 20.058 | 5.772 | 0.433 | 0.794 | 0.000 |

## Erythroblast QC comparison

| joint_erythroid_pancreatic_ge10 | n_cells | median_erythroid_umi | median_pancreatic_umi | median_total_umi | median_nFeature_RNA | median_erythroid_fraction | median_pancreatic_fraction | group |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| False | 251 | 30.000 | 7.000 | 1476.000 | 873.000 | 0.016 | 0.004 | All other erythroblasts |
| True | 636 | 40.000 | 23.000 | 6790.000 | 3056.000 | 0.006 | 0.005 | Erythroid-supported + pancreatic >=10 UMI |

## Erythroblast sample-level consistency

| geo_sample | Celltype | n_cells | erythroid_supported_pct | pancreatic_ge5_pct | pancreatic_ge10_pct | joint_ge5_pct | joint_ge10_pct | median_erythroid_umi | median_pancreatic_umi | median_total_umi |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSM7221604 | Erythroblast | 106 | 99.057 | 91.509 | 74.528 | 90.566 | 73.585 | 49.500 | 19.500 | 5919.000 |
| GSM7221605 | Erythroblast | 206 | 98.544 | 92.718 | 64.563 | 91.748 | 63.592 | 31.000 | 13.000 | 3660.000 |
| GSM7221606 | Erythroblast | 62 | 95.161 | 95.161 | 72.581 | 90.323 | 67.742 | 36.500 | 15.000 | 4378.500 |
| GSM7221607 | Erythroblast | 96 | 97.917 | 94.792 | 82.292 | 92.708 | 80.208 | 41.500 | 19.500 | 7642.500 |
| GSM7221608 | Erythroblast | 253 | 96.838 | 93.676 | 69.960 | 91.700 | 68.379 | 34.000 | 13.000 | 3515.000 |
| GSM7221609 | Erythroblast | 164 | 98.780 | 97.561 | 82.317 | 96.951 | 82.317 | 40.000 | 24.500 | 6241.000 |

## Interpretation cautions

The analysis can establish whether marker counts occur in the same cell
barcodes and whether the signal is concentrated in a subset of cells.
It cannot, on its own, distinguish among ambient RNA, multiplets, annotation
problems, technical effects, or genuine biological expression.

High marker counts and co-expression should therefore be treated as evidence
that needs further investigation, not as proof of contamination or doublets.
Sample-level patterns also need cautious interpretation because there are only
two samples per developmental stage, and cells from one sample are not
independent biological replicates.

## Output files

- `results/pancreatic_signal_diagnostics/joint_erythroid_pancreatic_cell_metrics.tsv.gz`
- `results/pancreatic_signal_diagnostics/joint_expression_summary_by_celltype.tsv`
- `results/pancreatic_signal_diagnostics/erythroblast_joint_signal_qc_comparison.tsv`
- `results/pancreatic_signal_diagnostics/joint_expression_summary_by_sample_celltype.tsv`
- `results/pancreatic_signal_diagnostics/erythroblast_joint_signal_by_sample.tsv`
- `results/pancreatic_signal_diagnostics/pancreatic_pairwise_coexpression_ge5_by_celltype.tsv`
- `results/pancreatic_signal_diagnostics/erythroblast_highest_joint_marker_profiles.tsv`
- Figures 5–7 in `figures/pancreatic_signal_diagnostics/`
