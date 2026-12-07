# High-complexity erythroblasts with joint pancreatic expression

## Objective

This analysis characterises erythroblasts that show both endocrine and
exocrine pancreatic-associated expression while also having high library
complexity.

The purpose is to determine whether the joint expression pattern is
concentrated in a distinct high-complexity subset.

## Dataset and selection criteria

- Total cells in input table: 76,391
- Erythroblasts analysed: 887
- Samples: 6
- High complexity: top 10% within each sample for both total UMI counts
  and detected genes.
- Joint pancreatic expression: at least 5 endocrine UMIs and at least
  5 exocrine UMIs.

A stricter joint-expression threshold of at least 10 UMIs in each module
was also recorded.

## Main findings

- High-complexity joint-expression candidates: **81**
  (9.13% of erythroblasts).
- Candidates also meeting the stricter joint >=10 threshold:
  **6.65% of all erythroblasts**.
- Median total UMI counts in candidates: **23051**.
- Median total UMI counts in other erythroblasts: **4138**.
- Median detected genes in candidates: **6171**.
- Median detected genes in other erythroblasts: **2128**.
- Erythroid-supported candidates: **97.53%**.

## Expression-group summary

| expression_group | n_cells | median_total_umi | median_detected_genes | median_erythroid_umi | median_endocrine_umi | median_exocrine_umi | median_erythroid_genes | pct_erythroid_supported | pct_of_erythroblasts |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| High complexity + joint expression | 81 | 23051.000 | 6171.000 | 74.000 | 14.000 | 54.000 | 10.000 | 97.531 | 9.132 |
| High complexity, no joint expression | 3 | 15615.000 | 4859.000 | 75.000 | 4.000 | 14.000 | 8.000 | 100.000 | 0.338 |
| Joint expression, not high complexity | 369 | 7495.000 | 3183.000 | 41.000 | 8.000 | 14.000 | 9.000 | 98.916 | 41.601 |
| Neither | 434 | 2081.000 | 1263.000 | 29.000 | 3.000 | 6.000 | 8.000 | 97.005 | 48.929 |

## Candidate distribution by sample

| geo_sample | ucsc_sample | n_erythroblasts | n_high_complexity | n_joint_ge5 | n_candidates | n_candidates_ge10 | candidate_pct_of_erythroblasts | candidate_pct_of_high_complexity |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSM7221604 | S1 | 106 | 10 | 63 | 10 | 8 | 9.434 | 100.000 |
| GSM7221605 | S2 | 206 | 20 | 75 | 20 | 16 | 9.709 | 100.000 |
| GSM7221606 | S3 | 62 | 5 | 38 | 4 | 2 | 6.452 | 80.000 |
| GSM7221607 | S4 | 96 | 10 | 53 | 10 | 7 | 10.417 | 100.000 |
| GSM7221608 | S5 | 253 | 23 | 118 | 21 | 14 | 8.300 | 91.304 |
| GSM7221609 | S6 | 164 | 16 | 103 | 16 | 12 | 9.756 | 100.000 |

## Individual marker expression

The following table compares marker expression in all erythroblasts,
high-complexity joint-expression candidates and the remaining erythroblasts.

| group | gene | n_cells | pct_positive | pct_ge5_umi | median_umi | mean_umi | total_gene_umi |
| --- | --- | --- | --- | --- | --- | --- | --- |
| All erythroblasts | HBA1 | 887 | 92.559 | 51.409 | 5.000 | 10.370 | 9198 |
| All erythroblasts | HBA2 | 887 | 90.981 | 53.664 | 5.000 | 11.205 | 9939 |
| All erythroblasts | HBB | 887 | 50.733 | 10.485 | 1.000 | 1.711 | 1518 |
| All erythroblasts | HBG1 | 887 | 10.259 | 0.113 | 0.000 | 0.129 | 114 |
| All erythroblasts | HBG2 | 887 | 0.000 | 0.000 | 0.000 | 0.000 | 0 |
| All erythroblasts | GYPA | 887 | 74.634 | 23.563 | 2.000 | 3.095 | 2745 |
| All erythroblasts | GYPB | 887 | 74.746 | 23.224 | 2.000 | 2.945 | 2612 |
| All erythroblasts | ALAS2 | 887 | 79.369 | 20.631 | 2.000 | 2.937 | 2605 |
| All erythroblasts | AHSP | 887 | 40.586 | 3.833 | 0.000 | 0.949 | 842 |
| All erythroblasts | KLF1 | 887 | 44.081 | 1.015 | 0.000 | 0.746 | 662 |
| All erythroblasts | SLC4A1 | 887 | 89.853 | 57.384 | 5.000 | 7.050 | 6253 |
| All erythroblasts | TFRC | 887 | 92.897 | 60.767 | 6.000 | 9.415 | 8351 |
| All erythroblasts | EPOR | 887 | 48.591 | 4.397 | 0.000 | 1.027 | 911 |
| All erythroblasts | BPGM | 887 | 29.538 | 0.225 | 0.000 | 0.409 | 363 |
| All erythroblasts | CA1 | 887 | 6.426 | 0.000 | 0.000 | 0.082 | 73 |
| All erythroblasts | INS | 887 | 81.962 | 20.519 | 2.000 | 3.268 | 2899 |
| All erythroblasts | GCG | 887 | 61.443 | 5.524 | 1.000 | 1.822 | 1616 |
| All erythroblasts | SST | 887 | 76.212 | 15.107 | 2.000 | 2.505 | 2222 |
| All erythroblasts | PPY | 887 | 0.113 | 0.000 | 0.000 | 0.001 | 1 |
| All erythroblasts | CPA1 | 887 | 97.294 | 59.526 | 6.000 | 14.245 | 12635 |
| All erythroblasts | PRSS1 | 887 | 79.594 | 25.479 | 2.000 | 4.142 | 3674 |
| All erythroblasts | CTRB1 | 887 | 57.046 | 12.627 | 1.000 | 1.914 | 1698 |
| All erythroblasts | AMY2A | 887 | 0.000 | 0.000 | 0.000 | 0.000 | 0 |
| High-complexity joint candidates | HBA1 | 81 | 95.062 | 76.543 | 8.000 | 13.481 | 1092 |
| High-complexity joint candidates | HBA2 | 81 | 91.358 | 66.667 | 7.000 | 14.123 | 1144 |
| High-complexity joint candidates | HBB | 81 | 45.679 | 12.346 | 0.000 | 2.074 | 168 |
| High-complexity joint candidates | HBG1 | 81 | 7.407 | 0.000 | 0.000 | 0.086 | 7 |
| High-complexity joint candidates | HBG2 | 81 | 0.000 | 0.000 | 0.000 | 0.000 | 0 |
| High-complexity joint candidates | GYPA | 81 | 87.654 | 51.852 | 5.000 | 5.580 | 452 |
| High-complexity joint candidates | GYPB | 81 | 85.185 | 46.914 | 4.000 | 4.630 | 375 |
| High-complexity joint candidates | ALAS2 | 81 | 91.358 | 44.444 | 4.000 | 5.123 | 415 |
| High-complexity joint candidates | AHSP | 81 | 53.086 | 9.877 | 1.000 | 1.432 | 116 |
| High-complexity joint candidates | KLF1 | 81 | 62.963 | 2.469 | 1.000 | 1.370 | 111 |
| High-complexity joint candidates | SLC4A1 | 81 | 88.889 | 75.309 | 9.000 | 10.519 | 852 |
| High-complexity joint candidates | TFRC | 81 | 98.765 | 87.654 | 17.000 | 20.667 | 1674 |
| High-complexity joint candidates | EPOR | 81 | 76.543 | 20.988 | 2.000 | 2.407 | 195 |
| High-complexity joint candidates | BPGM | 81 | 33.333 | 0.000 | 0.000 | 0.481 | 39 |
| High-complexity joint candidates | CA1 | 81 | 18.519 | 0.000 | 0.000 | 0.222 | 18 |
| High-complexity joint candidates | INS | 81 | 100.000 | 62.963 | 6.000 | 8.951 | 725 |
| High-complexity joint candidates | GCG | 81 | 86.420 | 22.222 | 2.000 | 7.975 | 646 |
| High-complexity joint candidates | SST | 81 | 95.062 | 49.383 | 4.000 | 5.284 | 428 |
| High-complexity joint candidates | PPY | 81 | 0.000 | 0.000 | 0.000 | 0.000 | 0 |
| High-complexity joint candidates | CPA1 | 81 | 100.000 | 97.531 | 33.000 | 49.951 | 4046 |
| High-complexity joint candidates | PRSS1 | 81 | 96.296 | 75.309 | 10.000 | 14.988 | 1214 |
| High-complexity joint candidates | CTRB1 | 81 | 91.358 | 55.556 | 6.000 | 6.815 | 552 |
| High-complexity joint candidates | AMY2A | 81 | 0.000 | 0.000 | 0.000 | 0.000 | 0 |
| Other erythroblasts | HBA1 | 806 | 92.308 | 48.883 | 4.000 | 10.057 | 8106 |
| Other erythroblasts | HBA2 | 806 | 90.943 | 52.357 | 5.000 | 10.912 | 8795 |
| Other erythroblasts | HBB | 806 | 51.241 | 10.298 | 1.000 | 1.675 | 1350 |
| Other erythroblasts | HBG1 | 806 | 10.546 | 0.124 | 0.000 | 0.133 | 107 |
| Other erythroblasts | HBG2 | 806 | 0.000 | 0.000 | 0.000 | 0.000 | 0 |
| Other erythroblasts | GYPA | 806 | 73.325 | 20.720 | 2.000 | 2.845 | 2293 |
| Other erythroblasts | GYPB | 806 | 73.697 | 20.844 | 2.000 | 2.775 | 2237 |
| Other erythroblasts | ALAS2 | 806 | 78.164 | 18.238 | 2.000 | 2.717 | 2190 |
| Other erythroblasts | AHSP | 806 | 39.330 | 3.226 | 0.000 | 0.901 | 726 |
| Other erythroblasts | KLF1 | 806 | 42.184 | 0.868 | 0.000 | 0.684 | 551 |
| Other erythroblasts | SLC4A1 | 806 | 89.950 | 55.583 | 5.000 | 6.701 | 5401 |
| Other erythroblasts | TFRC | 806 | 92.308 | 58.065 | 6.000 | 8.284 | 6677 |
| Other erythroblasts | EPOR | 806 | 45.782 | 2.730 | 0.000 | 0.888 | 716 |
| Other erythroblasts | BPGM | 806 | 29.156 | 0.248 | 0.000 | 0.402 | 324 |

## Candidate versus other erythroblasts

| group | n_cells | median_total_umi | median_detected_genes | median_erythroid_umi | median_erythroid_genes | median_endocrine_umi | median_exocrine_umi | pct_erythroid_supported |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| High-complexity joint candidates | 81 | 23051.000 | 6171.000 | 74.000 | 10.000 | 14.000 | 54.000 | 97.531 |
| Other erythroblasts | 806 | 4138.000 | 2127.500 | 35.500 | 8.000 | 5.000 | 8.000 | 97.891 |

## Figures

### Figure 23. Erythroblast complexity landscape

![Erythroblast complexity landscape](figures/pancreatic_signal_diagnostics/high_complexity/figure_23_erythroblast_complexity_landscape.png)

### Figure 24. Complexity comparison across expression groups

![Complexity comparison](figures/pancreatic_signal_diagnostics/high_complexity/figure_24_complexity_comparison_by_expression_group.png)

### Figure 25. Marker expression in high-complexity candidates

![Candidate marker expression heatmap](figures/pancreatic_signal_diagnostics/high_complexity/figure_25_candidate_cell_marker_expression_heatmap.png)

### Figure 26. Candidate distribution across samples

![Candidate distribution across samples](figures/pancreatic_signal_diagnostics/high_complexity/figure_26_candidate_distribution_across_samples.png)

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
