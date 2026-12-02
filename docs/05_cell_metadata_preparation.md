# 5. Cell Metadata Preparation

## 5.1 Objective

To integrate cell barcode information from the four GSE197064
expression libraries with their corresponding demultiplexing
metadata, producing a unified cell-level metadata table.

This step establishes a consistent metadata structure before
AnnData construction and downstream quality control.

## 5.2 Input Data

Four expression libraries were processed:

| Library | Developmental stages |
|---|---|
| GSM5907965 | 12, 13 and 13 PCW |
| GSM5907966 | 12, 14 and 19 PCW |
| GSM5907967 | 13, 14 and 19 PCW |
| GSM5907968 | 15, 18 and 20 PCW |

The demultiplexing files have different column names.
GSM5907967 uses `Vireo-Genotypes`, while the other libraries
use `Gestation age`.

## 5.3 Processing

Script: `scripts/02_build_cell_metadata.py`

The script:

1. Extracts unique expression barcodes.
2. Reads the corresponding demultiplexing metadata.
3. Identifies barcode and assignment columns.
4. Checks for conflicting barcode assignments.
5. Joins expression barcodes with metadata.
6. Retains expression barcodes without metadata matches.
7. Classifies assignment status.
8. Normalises developmental-stage labels.
9. Combines all four libraries.

## 5.4 Developmental-Stage Normalisation

Original labels are preserved in `original_assignment`.

The `developmental_stage` field contains the normalised stage.

For example, `13PCW_1` is retained as the original assignment
but mapped to `13PCW` for developmental-stage analysis.

Unassigned cells, doublets and cells without metadata matches
are not given a developmental-stage label.

## 5.5 Results

| Library | Total cells | Stage assigned | Unassigned | Doublets | No metadata |
|---|---:|---:|---:|---:|---:|
| GSM5907965 | 8,754 | 7,929 | 0 | 0 | 825 |
| GSM5907966 | 5,522 | 5,313 | 0 | 0 | 209 |
| GSM5907967 | 6,785 | 6,359 | 109 | 317 | 0 |
| GSM5907968 | 7,369 | 6,689 | 476 | 204 | 0 |
| **Total** | **28,430** | **26,290** | **585** | **521** | **1,034** |

All 28,430 expression barcodes were retained in the unified table.

## 5.6 Interpretation and Limitations

The unified table provides a consistent metadata structure
across the four libraries.

The 1,034 cells without matching metadata assignments remain
available for subsequent investigation.

Stage assignment does not establish that a cell passes
expression quality-control criteria.

Similarly, the doublet and unassigned labels are preserved
rather than treated as ordinary developmental-stage assignments.

The four expression libraries represent pooled samples.
They must not automatically be interpreted as four independent
biological replicates.

The original specimen and donor structure requires further
investigation before selecting the appropriate statistical
replication strategy.

## 5.7 Output Files

- `results/dataset_audit/cell_metadata.tsv`
- `results/dataset_audit/cell_metadata_summary.tsv`

## 5.8 Next Step

Inspect gene-expression features and calculate cell-level
quality-control metrics, including detected genes, total
UMI counts and mitochondrial transcript proportions.

Quality-control thresholds will be selected after examining
the distributions of these metrics.
