# Investigation of Erythroid-Associated Gene Expression in GSM5907968

## 1. Background and reason for the investigation

During the initial quality-control assessment, GSM5907968 showed an unusual distribution of detected genes. Although this library had the highest median total UMI count among the four expression libraries (7,016 UMIs), it also had a considerably larger number of cells with fewer than 200 detected genes.

A total of 886 cells in GSM5907968 had fewer than 200 detected genes, representing approximately 12% of the library. This was substantially higher than the corresponding low-gene cell counts in the other libraries:

- GSM5907965: 145 cells
- GSM5907966: 114 cells
- GSM5907967: 58 cells
- GSM5907968: 886 cells

The coexistence of relatively high total UMI counts and very low detected-gene counts suggested that some cells might have their RNA counts concentrated in a small number of highly expressed genes. This matters because total UMI count alone does not adequately describe transcriptomic complexity. A cell can contain thousands of UMIs while expressing a relatively small number of distinct genes.

To investigate this pattern, we examined the contribution of individual genes to the total UMI count in the 886 low-gene cells.

## 2. Initial observations from low-gene cells

The initial investigation identified a strong haemoglobin-associated signal.

Among the 886 cells with fewer than 200 detected genes:

- Mean total UMI count was approximately 4,476.
- Mean number of detected genes was approximately 117.
- Median number of detected genes was 117.5.
- Median UMI count from the highest-expressed gene was 2,336.5.
- Median proportion of UMIs contributed by the highest-expressed gene was approximately 51.27%.
- Median mitochondrial percentage was 0%.

The most frequently dominant gene was **HBG2**, which was the highest-expressed gene in 820 of the 886 cells (92.55%). Other examples showed substantial expression of haemoglobin-related genes, including HBA1 and HBA2.

This suggested that the low detected-gene counts were not simply associated with uniformly weak RNA capture. Instead, a large proportion of the observed RNA signal was concentrated in a limited number of genes, particularly those encoding haemoglobin.

However, the dominance of haemoglobin genes alone was not sufficient to establish the biological identity of these cells. Haemoglobin transcripts can originate from erythroid cells, but their presence in a tissue-derived single-cell dataset can also be influenced by ambient RNA, cell contamination, or technical effects during tissue processing and library preparation.

We therefore extended the investigation beyond haemoglobin genes to examine a broader panel of erythroid-associated markers.

## 3. Initial erythroid-marker investigation

We selected two groups of genes for the investigation.

### 3.1 Haemoglobin-associated genes

The first group consisted of genes encoding haemoglobin chains:

- HBG2
- HBG1
- HBA1
- HBA2
- HBB
- HBD
- HBE1

These genes encode components of haemoglobin and are strongly associated with erythroid differentiation and oxygen transport. The presence of several haemoglobin transcripts can indicate an erythroid-associated expression profile, although haemoglobin expression alone does not establish that a cell is an intact erythroid cell.

### 3.2 Other erythroid-associated genes

The second group included:

- GYPA
- GYPB
- ALAS2
- SLC4A1
- AHSP
- KLF1
- TFRC
- EPOR
- BPGM
- CA1

These genes represent additional aspects of erythroid biology.

For example, GYPA and GYPB encode glycophorins associated with the erythrocyte membrane, while SLC4A1 encodes an important red-cell membrane protein involved in anion exchange. ALAS2 participates in erythroid haem biosynthesis, and AHSP helps stabilise free alpha-globin chains. KLF1 is a transcription factor involved in erythroid gene regulation. TFRC and EPOR are associated with iron uptake and erythroid development, respectively.

BPGM contributes to the production of 2,3-bisphosphoglycerate, which regulates haemoglobin oxygen affinity. CA1 encodes carbonic anhydrase 1, an enzyme involved in carbon dioxide transport and acid-base regulation in erythrocytes.

The purpose of examining both groups was to determine whether the observed signal was limited mainly to haemoglobin transcripts or accompanied by expression of other genes associated with erythroid cells.

## 4. Why the original script required correction

The first version of the erythroid-marker analysis produced a table containing cells in which at least one of the selected markers was detected.

This introduced an important denominator problem.

Cells with no detected erythroid markers were excluded from the marker-profile table. Consequently, the number of cells reported for each library represented only marker-positive cells, rather than the total number of expression barcodes in that library.

For example, the original analysis reported 7,166 marker-positive profiles for GSM5907968. However, the complete expression matrix contained 7,369 cells.

The difference consisted of cells with no detected genes from the selected marker panel.

Using only marker-positive cells as the denominator can make marker prevalence appear higher than it actually is across the complete library. It also makes comparisons between libraries less reliable because the reported percentages do not represent the same underlying population of cells.

The problem was particularly relevant to the low-gene investigation. Of the 886 low-gene cells, 878 had at least one selected marker detected. The original analysis therefore omitted eight cells from the marker-profile table.

Although this difference was small for the low-gene subset, the same filtering approach affected the interpretation of the library-wide results.

### 4.1 Correction implemented

The script was revised to begin with the complete cell QC table rather than a table containing only marker-positive cells.

The corrected procedure:

1. Retains every expression barcode in each library.
2. Calculates the counts for the selected erythroid-associated genes.
3. Joins the marker counts to the complete cell table.
4. Assigns zero marker counts to cells where none of the selected genes was detected.
5. Calculates marker-positive cell counts using all expression cells as the denominator.
6. Retains the complete set of cells in the output profiles.

This correction does not change the underlying expression measurements. It changes how cells are represented and how marker prevalence is calculated.

The corrected outputs are:

- `results/quality_control/erythroid_marker_cell_profiles.tsv`
- `results/quality_control/erythroid_marker_summary_by_library.tsv`

## 5. Corrected results

The corrected analysis included all 28,430 expression cells across the four libraries.

| Library | All expression cells | Haemoglobin-positive | Other erythroid-marker-positive | Positive for both groups | Any marker-positive |
|---|---:|---:|---:|---:|---:|
| GSM5907965 | 8,754 | 2,505 (28.62%) | 3,746 (42.79%) | 1,334 (15.24%) | 4,917 (56.17%) |
| GSM5907966 | 5,522 | 1,645 (29.79%) | 2,120 (38.39%) | 799 (14.47%) | 2,966 (53.71%) |
| GSM5907967 | 6,785 | 1,064 (15.68%) | 2,485 (36.62%) | 442 (6.51%) | 3,107 (45.79%) |
| GSM5907968 | 7,369 | 7,130 (96.76%) | 4,262 (57.84%) | 4,226 (57.35%) | 7,166 (97.25%) |

A cell was considered positive for a marker group if at least one gene from that group was detected. Therefore, these categories describe detection of selected transcripts, not confirmed cell identities.

### 5.1 Haemoglobin-associated expression

The most striking result was the high prevalence of haemoglobin-associated gene expression in GSM5907968.

A total of 7,130 cells (96.76%) expressed at least one of the selected haemoglobin genes. This was substantially higher than the proportions observed in the other libraries, where haemoglobin-positive cells ranged from 15.68% to 29.79%.

The difference is too large to be treated as an ordinary variation in the number of marker-positive cells without further investigation.

The individual gene counts also show that the signal was distributed across several haemoglobin genes:

| Gene | Positive cells in GSM5907968 |
|---|---:|
| HBG2 | 6,244 |
| HBG1 | 2,078 |
| HBA1 | 5,478 |
| HBA2 | 6,068 |
| HBB | 3,331 |
| HBD | 95 |
| HBE1 | 59 |

HBG2, HBA1 and HBA2 were particularly frequent. This is consistent with a strong haemoglobin-associated transcriptional signal.

### 5.2 Other erythroid-associated expression

A total of 4,262 cells (57.84%) in GSM5907968 expressed at least one of the additional erythroid-associated markers.

The most frequently detected genes in this group included:

- GYPA: 1,225 cells
- GYPB: 1,334 cells
- ALAS2: 1,895 cells
- SLC4A1: 1,198 cells
- AHSP: 2,001 cells
- KLF1: 713 cells
- TFRC: 2,145 cells
- EPOR: 451 cells
- BPGM: 2,267 cells
- CA1: 74 cells

The detection of these genes alongside haemoglobin-associated transcripts provides a broader erythroid-associated expression pattern than haemoglobin expression alone.

However, the genes differ in their biological specificity and expression patterns. Their detection should not be interpreted as equivalent evidence for erythroid identity. In particular, the presence of a transcript in a cell barcode does not establish that the corresponding gene is actively expressed by an intact cell.

### 5.3 Co-detection of both marker groups

In GSM5907968, 4,226 cells (57.35%) were positive for both haemoglobin-associated genes and the additional erythroid-associated marker group.

The corresponding proportions in the other libraries were much lower:

- GSM5907965: 15.24%
- GSM5907966: 14.47%
- GSM5907967: 6.51%
- GSM5907968: 57.35%

This co-detection is an important observation because it shows that the GSM5907968 signal is not limited to the detection of haemoglobin transcripts alone.

Nevertheless, co-detection of selected markers does not prove that all these barcodes represent intact erythroid cells. The expression data must be interpreted alongside cell annotations, transcript distribution, sample information and the possibility of technical contamination.

## 6. Corrected results in the low-gene cell subset

The corrected analysis also retained all 886 cells with fewer than 200 detected genes.

| Measurement | Number of cells |
|---|---:|
| Total low-gene cells | 886 |
| Haemoglobin-positive | 878 |
| Other erythroid-marker-positive | 722 |
| Positive for both groups | 722 |
| No selected markers detected | 8 |

Therefore:

- 99.10% of the low-gene cells were haemoglobin-positive.
- 81.49% were positive for at least one additional erythroid-associated marker.
- 81.49% were positive for both marker groups.
- Eight cells (0.90%) had none of the selected markers detected.

The individual gene counts were:

| Gene | Positive low-gene cells |
|---|---:|
| HBG2 | 870 |
| HBG1 | 761 |
| HBA1 | 859 |
| HBA2 | 865 |
| HBB | 855 |
| HBD | 4 |
| HBE1 | 21 |
| GYPA | 139 |
| GYPB | 267 |
| ALAS2 | 611 |
| SLC4A1 | 144 |
| AHSP | 509 |
| KLF1 | 15 |
| TFRC | 7 |
| EPOR | 2 |
| BPGM | 456 |
| CA1 | 14 |

The low-gene cells therefore show a strong haemoglobin-associated pattern, accompanied by detection of several additional erythroid-associated genes.

This makes the initial observation more biologically interesting. The low detected-gene counts are not simply a group of cells with little measurable RNA. Many of them contain substantial UMI counts concentrated in haemoglobin-associated transcripts.

## 7. Biological interpretation

### 7.1 Why haemoglobin transcripts are biologically important

Haemoglobin is the oxygen-binding protein found in red blood cells. Its production is a major feature of erythroid differentiation.

During erythropoiesis, developing erythroid cells progressively activate globin genes and the molecular machinery required for haemoglobin synthesis. This includes genes involved in globin-chain production, haem biosynthesis, iron handling, red-cell membrane formation and the regulation of erythroid maturation.

The high expression of HBG2, HBA1 and HBA2 in GSM5907968 is therefore consistent with a strong haemoglobin-associated transcriptional programme.

The presence of additional genes such as ALAS2, AHSP, GYPA, GYPB and SLC4A1 makes the observation more substantial than an isolated increase in one haemoglobin transcript.

For example, ALAS2 is involved in haem synthesis, while AHSP helps maintain the stability of alpha-globin chains. Glycophorins and SLC4A1 are associated with the erythroid membrane. Their co-detection suggests that at least part of the signal may involve more than the accumulation of globin transcripts alone.

### 7.2 Possible explanations for the GSM5907968 pattern

At this stage, several explanations remain possible.

**1. Erythroid cells or erythroid-associated material in the sample**

The library may contain a substantial contribution from erythroid cells or erythroid-derived material. If intact erythroid cells were captured, their high globin transcript abundance could explain why some barcodes contain many UMIs but relatively few detected genes.

This is biologically plausible, but the current marker analysis does not establish the presence or number of intact erythroid cells.

**2. Ambient RNA contamination**

During tissue dissociation, RNA released from damaged or lysed cells can remain in the suspension. This extracellular RNA can enter droplets containing other cells, producing apparent expression of genes that were not necessarily transcribed by the captured cell.

Haemoglobin transcripts can be particularly influential because they may be highly abundant in erythroid material. Ambient globin RNA could therefore contribute to the signal observed in cells that otherwise have low transcriptomic complexity.

However, the detection of additional erythroid-associated genes means that ambient haemoglobin RNA alone should not be assumed to explain the entire pattern.

**3. Doublets or mixed cellular barcodes**

A barcode may represent more than one cell. If an erythroid cell and another cell are captured together, the resulting expression profile can contain transcripts from both.

This possibility is relevant because the dataset includes a demultiplexing classification of doublets. However, the available doublet labels do not automatically identify every possible cell-cell doublet. The original study's cell annotations and additional doublet assessments will be needed before this explanation can be evaluated.

**4. Differences in sample composition or library preparation**

GSM5907968 contains the 15, 18 and 20 PCW samples, whereas the other libraries contain different combinations of developmental stages.

It is possible that the observed expression pattern reflects differences in the biological material contributing to this pool. Differences in tissue processing, cell recovery, sample composition or library preparation could also contribute.

The current analysis cannot distinguish these possibilities.

### 7.3 Why this matters for the pancreatic developmental trajectory study

The main objective of this project is to investigate the robustness of inferred pancreatic endocrine developmental trajectories.

A strong erythroid-associated signal in one library is relevant because it may affect the composition of the dataset used for downstream analysis.

For example, highly abundant haemoglobin transcripts may influence highly variable gene selection, dimensionality reduction and clustering. If erythroid-associated barcodes are included without investigation, they may form a distinct expression group or affect the relationships between other cell populations.

More importantly, the library is also the only source of the 15, 18 and 20 PCW stages in this dataset. This creates an important experimental-design issue: developmental stage and library identity are partly confounded.

Consequently, a difference observed between developmental stages could also reflect a difference associated with GSM5907968. We cannot automatically attribute every difference in gene expression or cell composition to developmental progression.

This is particularly important when reconstructing developmental trajectories. The presence of a library-specific expression pattern could influence the inferred cell-state structure and create apparent differences between developmental stages.

The erythroid-associated signal should therefore be investigated before finalising the cell-selection and quality-control strategy.

## 8. Current interpretation and limitations

The corrected analysis establishes three main observations:

1. GSM5907968 has an unusually high prevalence of haemoglobin-associated transcripts, with 96.76% of all expression cells positive for at least one selected haemoglobin gene.
2. A substantial proportion of the same library also expresses additional erythroid-associated markers, with 57.84% positive for at least one marker in the second group.
3. The low-gene cells are strongly enriched for this expression pattern: 878 of 886 are haemoglobin-positive, and 722 are positive for both marker groups.

Together, these findings support the presence of a pronounced erythroid-associated transcriptional signal in GSM5907968.

They do not yet establish whether the signal originates from intact erythroid cells, ambient RNA, doublets, or a combination of these sources.

The marker analysis is also based on detected transcripts rather than a validated cell-identity classification. A positive result means that at least one selected gene was detected; it does not establish that a cell belongs to a particular lineage.

No cells have been removed based on these findings. The current results are exploratory and will inform subsequent investigation rather than serve as a basis for immediate filtering.

## 9. Next investigation

The next step is to determine whether the erythroid-associated signal represents a distinct cell population, technical contamination, or a mixture of both.

This will require:

1. Comparing the expression profiles with the original cell-type annotations provided by the study.
2. Examining the expression of pancreatic endocrine, exocrine, ductal, endothelial and mesenchymal markers in the affected cells.
3. Investigating whether haemoglobin and other erythroid-associated genes are co-expressed within the same barcodes and how strongly they contribute to total UMI counts.
4. Comparing the distribution of erythroid-associated expression across developmental stages and libraries.
5. Assessing whether the affected cells show evidence of low transcriptomic complexity, doublets or ambient RNA contamination.
6. Reviewing the original study's sample and library preparation information to understand whether GSM5907968 differs from the other pools.

The outcome of this investigation will help determine whether these cells should be retained, excluded, or treated as a separate population during downstream trajectory analysis.

The decision will be based on the combined biological and technical evidence, not on haemoglobin expression or detected-gene count alone.
