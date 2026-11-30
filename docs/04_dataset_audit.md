# 4. Dataset Audit: Human Fetal Pancreatic Single-Cell Transcriptomics

## 4.1 Dataset Identification

The initial dataset selected for this project is GEO accession GSE197064.

**Dataset title:** Single-cell transcriptomic and spatial landscapes of the developing human pancreas.

**Primary publication:** Olaniru et al. (2023), Cell Metabolism.

**Organism:** Homo sapiens.

**Tissue:** Human fetal pancreas.

**Technology:** 10x Genomics single-cell RNA sequencing.

**Genome reference:** GRCh38/hg38.

**Developmental stages:** 12, 13, 14, 15, 18, 19 and 20 post-conception weeks (PCW).

**Data repository:** NCBI Gene Expression Omnibus.

Dataset: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197064

Publication: https://doi.org/10.1016/j.cmet.2022.11.009

## 4.2 Experimental Design

The dataset contains four pooled gene-expression sequencing libraries and four corresponding hashtag oligonucleotide (HTO) libraries.

The gene-expression pools cover the following developmental stages:

| Pool | Developmental stages (PCW) |
|---|---|
| Pool 1 | 12, 13, 13 |
| Pool 2 | 12, 14, 19 |
| Pool 3 | 13, 14, 19 |
| Pool 4 | 15, 18, 20 |

Multiple pancreatic samples were pooled before sequencing and subsequently demultiplexed using cell hashing.

This design is important when evaluating sample identity, donor representation, developmental-stage effects and sequencing-associated variation.

The four pooled libraries must not be interpreted as four independent biological replicates for every developmental stage.

## 4.3 GEO Sample Records

### Gene-expression libraries

| GEO accession | Sample description |
|---|---|
| GSM5907965 | Pool 1: 12, 13 and 13 PCW |
| GSM5907966 | Pool 2: 12, 14 and 19 PCW |
| GSM5907967 | Pool 3: 13, 14 and 19 PCW |
| GSM5907968 | Pool 4: 15, 18 and 20 PCW |

### HTO libraries

| GEO accession | Sample description |
|---|---|
| GSM5907969 | Pool 1 HTO |
| GSM5907970 | Pool 2 HTO |
| GSM5907971 | Pool 3 HTO |
| GSM5907972 | Pool 4 HTO |

## 4.4 Available Data

The GEO series provides a supplementary archive:

`GSE197064_RAW.tar`

The archive contains processed gene-count matrices and demultiplexing information.

The processed expression matrices are described as five-column CSV files containing:

1. Cell barcode.
2. Feature ID.
3. Feature name.
4. Feature type.
5. UMI count.

Raw sequencing data are also available through the Sequence Read Archive (SRA).

For the initial analysis, processed count matrices will be prioritised to avoid unnecessary computational and storage requirements associated with raw FASTQ processing.

## 4.5 Original Analysis and Existing Work

The original authors published their analysis scripts:

https://github.com/olaniru/human-fetal-pancreas

Their analyses include:

- Single-cell RNA-seq integration.
- Cell population characterisation.
- Monocle 3 trajectory inference.
- Time-series trajectory analysis.
- Spatial trajectory inference.
- Integration of single-cell and spatial transcriptomics.

These existing analyses will serve as an important reference when establishing the scope of the present project.

The current investigation will not simply reproduce the original developmental atlas.

Instead, it will evaluate the sensitivity and consistency of inferred developmental relationships under different computational and sampling conditions.

## 4.6 Dataset Audit Objectives

Before proceeding to the main analysis, the following properties must be established.

### A. File integrity

- Confirm successful download of the supplementary archive.
- Verify archive integrity.
- Identify all files contained in the archive.
- Record file sizes and checksums.

### B. Expression matrix structure

- Identify the number of genes.
- Identify the number of cell barcodes.
- Examine the distribution of UMI counts.
- Confirm the representation of gene and other feature types.
- Check for duplicated or missing identifiers.

### C. Sample metadata

- Determine how individual cell barcodes map to developmental stages.
- Examine the demultiplexing information.
- Establish donor and sample identities where available.
- Identify cells with ambiguous or unsuccessful demultiplexing.

### D. Biological composition

- Determine the number of cells associated with each developmental stage.
- Identify the major pancreatic cell populations.
- Evaluate the representation of endocrine progenitors and differentiated endocrine populations.
- Assess the abundance of rare cellular populations.

### E. Analytical suitability

- Determine whether the dataset supports the proposed trajectory comparisons.
- Evaluate whether sample-level information is sufficient for sensitivity analyses.
- Identify limitations that could influence the interpretation of developmental trajectories.

## 4.7 Important Limitations to Evaluate

The following issues require particular attention:

1. Unequal cell representation across developmental stages.
2. Potential differences between pooled sequencing libraries.
3. Ambiguous or missing cell-hashing assignments.
4. Low representation of rare endocrine populations.
5. Differences in cellular composition between developmental stages.
6. Limited biological replication at some developmental stages.
7. The possibility that computationally inferred trajectories reflect sampling or technical effects rather than developmental biology.

## 4.8 Dataset Selection Status

**Primary candidate:** GSE197064.

**Status:** Provisionally selected; awaiting computational audit.

**Secondary candidate:** GSE197317, the companion human fetal pancreas spatial transcriptomics dataset.

The spatial dataset may provide complementary evidence for the organisation of cellular populations within developing pancreatic tissue.

## 4.9 Audit Decision

The final suitability of GSE197064 will be determined by the completeness of its expression matrices, sample metadata, donor information and cellular representation.

No assumptions about independent biological replication or developmental lineage relationships will be made before examining the actual data.

---

## References

1. Olaniru et al. (2023). Single-cell transcriptomic and spatial landscapes of the developing human pancreas.
   https://doi.org/10.1016/j.cmet.2022.11.009

2. GEO GSE197064.
   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197064

3. Original analysis repository.
   https://github.com/olaniru/human-fetal-pancreas

4. GEO GSE197317.
   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197317

**Document status:** Initial dataset audit plan.
