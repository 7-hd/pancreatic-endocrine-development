# Diagnostic investigation of pancreatic marker expression in GSE230403

## Objective

This analysis investigates unexpectedly broad pancreatic marker
detection across annotated fetal pancreas cell populations.
It distinguishes simple detection from higher raw UMI counts,
within-cell co-detection and sample-level consistency.

## Data

- Cells analysed: 76,391
- Annotated populations: 31
- GEO samples: 6
- Marker genes: 19

## Detection thresholds

Gene detection was evaluated at thresholds of at least 1, 2, 5
and 10 raw UMIs. These thresholds are descriptive sensitivity
checks, not validated biological cut-offs.

## Normalisation

Normalised expression is calculated as raw marker UMIs divided
by total cell UMIs and multiplied by 10,000.

## Interpretation

Detection of a marker does not by itself establish cell identity.
Higher raw counts, co-detection of multiple lineage-associated
genes and enrichment in expected populations provide additional
evidence, but none independently proves the origin of transcripts.

Pairwise co-detection measures the percentage of cells containing
both genes. It does not measure statistical association and can
be influenced by the individual detection frequencies.

The expected-versus-other comparisons are descriptive. Cell types
and markers are not necessarily exclusive to one population.

## Outputs

- `gene_expression_thresholds_by_celltype.tsv`
- `gene_expression_thresholds_by_sample_celltype.tsv`
- `expected_vs_other_population_expression.tsv`
- `pairwise_coexpression_by_celltype.tsv`
- `cell_level_panel_burden.tsv.gz`
- `erythroblast_marker_expression_by_sample.tsv`

Figures are saved in PNG, PDF and SVG formats.

## Limitations

This analysis cannot distinguish ambient RNA, multiplets,
biological expression, or annotation errors on its own.
The six samples should be interpreted in the context of their
original study design. Cells within a sample are not independent
biological replicates.

No cells have been removed or reclassified in this analysis.
