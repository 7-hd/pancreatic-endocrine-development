# Quality Control Assessment of the GSE197064 Single-Cell RNA-seq Dataset

## 1. Introduction

Following dataset acquisition and cell metadata preparation, an initial quality-control (QC) assessment was performed on the four gene-expression libraries from GSE197064.

The purpose of this assessment was to characterise the quality and complexity of the captured transcriptomes before proceeding to normalisation, dimensionality reduction, clustering and developmental trajectory inference.

Quality control is particularly important in single-cell RNA sequencing because individual cell barcodes can differ substantially in sequencing depth, RNA content, gene detection and mitochondrial transcript abundance. Some barcodes may represent damaged cells, low-quality captures, empty droplets containing ambient RNA, or multiple cells captured together.

Importantly, QC measurements are indicators of transcriptomic characteristics rather than definitive evidence of cell viability or identity. The initial assessment was therefore designed to identify unusual patterns and potential technical concerns without prematurely excluding cells.

## 2. Quality-control metrics

Four principal measurements were calculated for each expression barcode.

### 2.1 Total gene-expression UMI counts

The total UMI count represents the number of unique molecular identifiers assigned to gene-expression features in a barcode.

It provides an estimate of the amount of captured and sequenced RNA.

Very low UMI counts may indicate insufficient RNA capture, low cellular RNA content or an empty/low-content droplet. However, high UMI counts do not automatically indicate a high-quality cell because a barcode may contain transcripts from multiple cells or a highly abundant subset of genes.

### 2.2 Number of detected genes

The number of detected genes represents the number of distinct gene-expression features with at least one observed UMI in a barcode.

This metric provides an indication of transcriptomic complexity.

A cell with a high UMI count but very few detected genes may have its RNA counts concentrated in a limited number of highly expressed transcripts. Such a profile requires further investigation because it may reflect genuine specialised gene expression, contamination, or an unusual capture profile.

### 2.3 Mitochondrial transcript percentage

Mitochondrial percentage was calculated as:

\[
\text{Mitochondrial percentage}
=
\frac{\text{Mitochondrial UMI counts}}
{\text{Total gene-expression UMI counts}}
\times 100
\]

The mitochondrial gene panel included:

- MT-ATP6
- MT-ATP8
- MT-CO1
- MT-CO2
- MT-CO3
- MT-CYB
- MT-ND1
- MT-ND2
- MT-ND3
- MT-ND4
- MT-ND4L
- MT-ND5
- MT-ND6

A high mitochondrial percentage can be associated with cellular stress, membrane damage or loss of cytoplasmic RNA. However, mitochondrial proportions can also vary with cell type and biological state. Consequently, a single universal threshold should not be assumed to be appropriate for every population.

### 2.4 Antibody-capture UMI counts

The expression matrices also contained features classified as Antibody Capture.

These counts were separated from gene-expression counts and recorded independently. They were not included in total gene-expression UMI counts, detected-gene counts or mitochondrial percentage calculations.

This distinction is important because antibody-derived tags and RNA-derived counts represent different measurement types and should not be combined when calculating RNA quality metrics.

## 3. Computational procedure

The QC metrics were calculated using:

`scripts/03_calculate_qc_metrics.py`

The script processed the expression matrices in chunks rather than loading the complete long-format matrices into memory simultaneously.

For each library, it:

1. Read the expression matrix in manageable chunks.
2. Separated Gene Expression features from Antibody Capture features.
3. Summed gene-expression UMIs for each barcode.
4. Counted distinct detected genes for each barcode.
5. Identified mitochondrial gene counts using the defined mitochondrial gene panel.
6. Calculated mitochondrial percentage.
7. Recorded antibody-capture UMI counts separately.
8. Joined the resulting measurements to the unified cell metadata table.

No expression barcodes were removed during this calculation.

The output files were:

- `results/quality_control/cell_qc_metrics.tsv`
- `results/quality_control/qc_summary_by_library.tsv`
- `results/quality_control/qc_summary_by_stage.tsv`

The distributions were visualised using:

`scripts/04_plot_qc_distributions.py`

The generated figures included:

- `figures/quality_control/qc_total_umi_by_library.png`
- `figures/quality_control/qc_detected_genes_by_library.png`
- `figures/quality_control/qc_mitochondrial_percentage_by_library.png`
- `figures/quality_control/qc_umi_vs_detected_genes.png`
- `figures/quality_control/qc_detected_genes_by_stage.png`

An exploratory count table was also generated:

`figures/quality_control/exploratory_qc_counts.tsv`

## 4. Overall QC results

The assessment included all 28,430 expression barcodes across the four libraries.

| Library | Expression cells | Median total UMIs | Median detected genes | Median mitochondrial percentage |
|---|---:|---:|---:|---:|
| GSM5907965 | 8,754 | 6,419.5 | 2,241 | 4.25% |
| GSM5907966 | 5,522 | 5,890.5 | 2,083.5 | 4.80% |
| GSM5907967 | 6,785 | 5,457 | 1,971 | 4.52% |
| GSM5907968 | 7,369 | 7,016 | 1,681 | 1.33% |

The libraries showed differences in their median QC measurements.

GSM5907968 had the highest median total UMI count but the lowest median number of detected genes. Its median mitochondrial percentage was also considerably lower than those of the other libraries.

This combination suggests that the relationship between sequencing depth and transcriptomic complexity differs across the libraries.

In particular, the higher total UMI count in GSM5907968 does not translate into a correspondingly higher number of detected genes. This observation motivated a closer investigation of cells with unusually low detected-gene counts.

The median values alone are not sufficient to establish that one library is of better or worse quality than another. Differences in cell composition, RNA content, sample processing and library preparation may all contribute.

## 5. Distributional assessment

Median values provide a useful overview, but they can conceal unusual subpopulations. We therefore examined the distributions of the QC metrics using percentiles and visualisations.

### 5.1 Total UMI distribution

The total UMI distributions showed substantial variation between individual cells within each library.

The 10th-to-90th percentile ranges were:

| Library | 10th percentile | Median | 90th percentile |
|---|---:|---:|---:|
| GSM5907965 | 2,154 | 6,419.5 | 14,106.4 |
| GSM5907966 | 1,434.6 | 5,890.5 | 15,324.4 |
| GSM5907967 | 1,431.4 | 5,457 | 14,691.6 |
| GSM5907968 | 1,828.6 | 7,016 | 17,528.4 |

All four libraries contained cells with a broad range of UMI counts.

The distributions indicate that sequencing depth and captured RNA abundance vary considerably between barcodes. This variation needs to be considered during downstream normalisation and cell-selection decisions.

### 5.2 Detected-gene distribution

The detected-gene distributions revealed a particularly unusual pattern in GSM5907968.

| Library | 10th percentile | Median | 90th percentile |
|---|---:|---:|---:|
| GSM5907965 | 928.6 | 2,241 | 3,633.2 |
| GSM5907966 | 623.4 | 2,083.5 | 3,657.8 |
| GSM5907967 | 685.4 | 1,971 | 3,298.6 |
| GSM5907968 | 171 | 1,681 | 3,724.2 |

The 10th percentile for GSM5907968 was substantially lower than those of the other libraries.

This indicates that a subgroup of cells in GSM5907968 had very low detected-gene counts, even though the library had the highest median total UMI count.

This discrepancy was an important reason to investigate the relationship between total UMI counts and detected genes rather than using either metric independently.

### 5.3 Mitochondrial percentage distribution

The median mitochondrial percentages were relatively low across all libraries, ranging from 1.33% to 4.80%.

However, the upper tails of the distributions differed substantially.

The 90th percentile mitochondrial percentages were:

- GSM5907965: 9.84%
- GSM5907966: 13.44%
- GSM5907967: 10.64%
- GSM5907968: 4.91%

The 99th percentile values were considerably higher, indicating that a smaller number of cells had unusually high mitochondrial proportions.

These cells may warrant closer examination, but high mitochondrial percentage alone does not establish that a barcode is low quality.

An important additional observation was the number of cells with zero detected mitochondrial UMIs:

| Library | Cells with zero mitochondrial UMIs |
|---|---:|
| GSM5907965 | 26 |
| GSM5907966 | 15 |
| GSM5907967 | 15 |
| GSM5907968 | 578 |

The markedly higher number in GSM5907968 may reflect differences in expression composition, mitochondrial transcript detection or technical characteristics of the library. It should not automatically be interpreted as evidence of unusually healthy cells.

## 6. Exploratory identification of potentially unusual cells

To identify potentially unusual barcodes, we counted cells with fewer than 200 detected genes and cells with mitochondrial percentages above selected exploratory values.

These counts were used for investigation rather than as final filtering criteria.

| Library | Total cells | Fewer than 200 detected genes | Mitochondrial percentage above 20% | Mitochondrial percentage above 50% |
|---|---:|---:|---:|---:|
| GSM5907965 | 8,754 | 145 | 305 | 146 |
| GSM5907966 | 5,522 | 114 | 351 | 136 |
| GSM5907967 | 6,785 | 58 | 265 | 70 |
| GSM5907968 | 7,369 | 886 | 141 | 47 |

The most striking observation was the number of cells with fewer than 200 detected genes in GSM5907968.

There were 886 such cells, approximately 12.02% of the library. In comparison, the corresponding proportions were considerably lower in the other libraries.

This finding was unusual because GSM5907968 simultaneously had the highest median total UMI count.

It suggested that the low-gene cells might contain highly concentrated expression of a limited number of transcripts rather than simply having very low total RNA counts.

## 7. Biological interpretation of the initial QC findings

The relationship between total UMI count and detected genes is biologically informative.

In a typical single-cell RNA-seq dataset, an increase in captured RNA molecules often accompanies an increase in the number of detected genes, although the relationship is not perfectly linear.

A barcode containing many UMIs but very few distinct genes represents a different expression profile. It may indicate that a small number of highly abundant transcripts dominate the captured RNA.

This can occur in genuine biological populations. For example, specialised cells may express a restricted set of genes at very high abundance. It can also arise from technical effects, including ambient RNA contamination or mixed cellular barcodes.

The GSM5907968 pattern therefore required investigation before deciding whether these cells should be retained in the downstream analysis.

Importantly, the low-gene pattern was not sufficient to conclude that the cells were damaged or empty droplets. Their relatively substantial UMI counts indicated that measurable RNA was present.

The subsequent investigation of erythroid-associated markers identified a strong haemoglobin-associated signal in this library. That finding is documented separately in:

`docs/07_erythroid_marker_investigation.md`

The erythroid-associated signal provides a possible biological and technical explanation for why some cells have high UMI counts but very few detected genes. However, the source of that signal remains under investigation.

## 8. Developmental-stage representation and library confounding

The distribution of cells across developmental stages also revealed an important limitation in the dataset design.

| Developmental stage | GSM5907965 | GSM5907966 | GSM5907967 | GSM5907968 |
|---|---:|---:|---:|---:|
| 12 PCW | 2,494 | 1,828 | – | – |
| 13 PCW | 5,435 | – | 2,023 | – |
| 14 PCW | – | 1,688 | 2,057 | – |
| 15 PCW | – | – | – | 2,003 |
| 18 PCW | – | – | – | 2,564 |
| 19 PCW | – | 1,797 | 2,279 | – |
| 20 PCW | – | – | – | 2,122 |

PCW refers to post-conception weeks.

The distribution shows that developmental stages are not evenly represented across the four libraries.

In particular, the 15, 18 and 20 PCW stages are represented only in GSM5907968. Therefore, developmental stage and library identity are confounded for these stages.

This is a major consideration for the central research question.

If a transcriptional difference is observed between early and later developmental stages, it may reflect genuine developmental change, library-specific effects, or both.

Consequently, stage-associated differences must be interpreted cautiously. The study design does not allow every library effect to be separated from developmental-stage effects.

This limitation will also need to be considered when evaluating the robustness of inferred developmental trajectories under different sampling conditions.

## 9. Quality-control decisions

At this stage, no cells have been removed based on the exploratory QC findings.

The decision to postpone filtering is deliberate.

Applying arbitrary thresholds at this point could remove biologically meaningful populations or disproportionately affect cells from a particular developmental stage or library.

For example, excluding every barcode with fewer than 200 detected genes could disproportionately remove cells from GSM5907968. Before doing so, we need to understand whether these cells represent a genuine biological population, technical contamination or a mixture of both.

Similarly, a high mitochondrial percentage should be evaluated alongside total UMI counts, detected genes, cell identity and the overall distribution within each library.

The final QC strategy should therefore be informed by:

1. The distributions of QC metrics.
2. The biological identity of unusual cell populations.
3. The original study's cell annotations.
4. Potential ambient RNA contamination.
5. Potential doublets.
6. The representation of developmental stages across libraries.

The purpose is not simply to maximise the number of retained cells, but to preserve biologically meaningful information while limiting technical artefacts.

## 10. Implications for downstream trajectory analysis

Quality control is especially important for this project because trajectory inference depends on the structure of the expression space.

Low-quality barcodes, contaminating transcripts and mixed-cell profiles can influence highly variable gene selection, dimensionality reduction, neighbourhood graphs and clustering.

These effects may subsequently influence the inferred relationships between progenitor and differentiated cell populations.

The unusual GSM5907968 expression pattern is particularly important because the same library contains all cells assigned to 15, 18 and 20 PCW.

If this pattern is not understood, it could complicate the interpretation of differences between developmental stages.

The downstream analysis will therefore need to distinguish between:

- Genuine developmental transitions.
- Differences in cell-population composition.
- Library-associated technical effects.
- Effects introduced by cell selection and QC decisions.

This distinction is central to evaluating whether inferred pancreatic endocrine developmental trajectories are robust to computational and sampling conditions.

## 11. Conclusion

The initial QC assessment identified variation in sequencing depth, transcriptomic complexity and mitochondrial transcript proportions across the four GSE197064 expression libraries.

The most notable finding was GSM5907968, which had the highest median total UMI count but the lowest median detected-gene count.

A total of 886 cells in this library had fewer than 200 detected genes, representing approximately 12.02% of its expression barcodes.

This pattern prompted a focused investigation of the genes contributing to the unusually high UMI counts in these cells. The subsequent erythroid-marker investigation identified a pronounced haemoglobin-associated expression signal across GSM5907968.

The findings demonstrate why QC should not rely on fixed thresholds or individual metrics in isolation.

No final filtering decisions have been made. Further investigation of cell identity, erythroid-associated expression, potential contamination and library composition is required before defining the cell population for downstream trajectory analysis.
