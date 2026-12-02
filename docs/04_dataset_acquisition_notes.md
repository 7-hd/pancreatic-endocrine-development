# Dataset Audit: GSE197064

## 1. Dataset identification

- **GEO accession:** GSE197064
- **Study:** Single-cell transcriptomic and spatial landscapes of the developing human pancreas
- **Organism:** Homo sapiens
- **Tissue:** Developing human pancreas
- **Technology:** 10x Genomics single-cell RNA sequencing
- **Reference genome:** GRCh38 (hg38)
- **Source:** NCBI Gene Expression Omnibus
- **Supplementary archive:** GSE197064_RAW.tar
- **Source URL:** https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197064/suppl/GSE197064_RAW.tar

## 2. Data acquisition

The processed supplementary archive was downloaded on 30 November 2026.

- **Archive size:** 528,680,960 bytes (approximately 504.19 MB)
- **Download status:** Successful
- **Extraction status:** Successful
- **Gzip integrity check:** Passed

The original archive is preserved in:

`data/raw/GSE197064_RAW.tar`

Extracted files are stored in:

`data/processed/GSE197064/`

## 3. Archive contents

The archive contains eight compressed CSV files:

| Library | Expression matrix | Demultiplexing file |
|---|---|---|
| GSM5907965 | GSM5907965_121313_final_matrix.csv.gz | GSM5907965_demultiplexing_121313PCW.csv.gz |
| GSM5907966 | GSM5907966_121419_final_matrix.csv.gz | GSM5907966_demultiplexing_121419PCW.csv.gz |
| GSM5907967 | GSM5907967_131419_final_matrix.csv.gz | GSM5907967_demultiplexing_131419PCW.csv.gz |
| GSM5907968 | GSM5907968_151820_final_matrix.csv.gz | GSM5907968_demultiplexing_151820PCW.csv.gz |

## 4. Preliminary expression matrix inspection

The expression matrix is a long-format CSV with five columns:

1. Cell barcode
2. Feature ID
3. Feature name
4. Feature type
5. UMI count

Two feature types were observed:

- Gene Expression
- Antibody Capture

These feature types will be handled separately during data processing.

## 5. Demultiplexing information

Each demultiplexing file contains:

- Barcode
- Gestation age

Example developmental-stage labels observed include:

- 12PCW
- 13PCW
- 13PCW_1

The demultiplexing information will be used to associate cell barcodes with developmental stages.

Labels with suffixes will not be merged or interpreted until their biological meaning is established.

## 6. Initial data-quality observations

- All eight expected files were extracted.
- Gzip integrity checks completed without errors.
- Expression matrices and demultiplexing files are present.
- Expression data and developmental-stage metadata are stored separately.

## 7. Outstanding audit tasks

- [ ] Count total and unique barcodes in each demultiplexing file.
- [ ] Determine cell counts by developmental-stage label.
- [ ] Check missing and duplicated barcode records.
- [ ] Verify barcode correspondence between expression matrices and demultiplexing files.
- [ ] Determine the meaning of suffixed developmental-stage labels.
- [ ] Establish the relationship between pooled libraries, individual samples and biological donors.
- [ ] Assess gene-expression and antibody-capture feature distributions.
- [ ] Document any exclusions and processing decisions.

## 8. Important analytical considerations

The four expression libraries represent pooled samples. They must not automatically be treated as four independent biological replicates.

Similarly, cells are not independent biological replicates.

Developmental-stage comparisons must account for the original sample and pooling structure to avoid pseudoreplication.

## 9. Next step

Perform a barcode and developmental-stage audit across all four libraries before constructing AnnData objects or beginning downstream analysis.
