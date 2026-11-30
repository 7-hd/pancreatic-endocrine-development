# Robustness of Inferred Pancreatic Endocrine Developmental Trajectories

## Project Overview

Single-cell RNA sequencing has made it possible to investigate cellular heterogeneity and reconstruct potential developmental trajectories from gene expression data.

In pancreatic development, trajectory inference approaches have been used to study the progression of pancreatic progenitor populations towards endocrine progenitors and specialised hormone-producing cells, including alpha, beta, delta, pancreatic polypeptide and epsilon cells.

However, computationally inferred trajectories can depend on analytical choices and the composition of the sampled cellular population. Different computational methods, developmental-stage representation and the abundance of rare cell populations may influence the resulting developmental interpretations.

This project investigates the robustness of inferred pancreatic endocrine developmental trajectories under different computational and sampling conditions using publicly available single-cell transcriptomic data.

## Primary Research Question

How sensitive are inferred pancreatic endocrine developmental trajectories to computational method selection, developmental-stage sampling and changes in cellular population composition?

## Research Objectives

1. Characterise pancreatic endocrine progenitor and differentiated endocrine cell populations using single-cell transcriptomic data.
2. Reconstruct potential developmental trajectories using selected computational approaches.
3. Quantify agreement between alternative trajectory reconstructions using appropriate statistical and graph-based measures.
4. Evaluate the effects of developmental-stage exclusion and cellular population perturbation on inferred developmental relationships.
5. Identify stable and unstable transcriptional programmes associated with endocrine differentiation.
6. Interpret the findings in relation to established pancreatic developmental biology and experimental lineage-tracing evidence.

## Computational Approach

The proposed analytical workflow includes:

- Public single-cell RNA sequencing data acquisition and dataset assessment.
- Quality control and preprocessing.
- Normalisation and dimensionality reduction.
- Cell clustering and population annotation.
- Identification of established pancreatic endocrine marker genes.
- Developmental trajectory reconstruction.
- Comparison of alternative trajectory-inference methods.
- Systematic developmental-stage exclusion and cell-population perturbation experiments.
- Quantitative assessment of trajectory stability.
- Biological interpretation of stable and variable developmental patterns.

## Trajectory-Inference Methods

The computational methods under consideration include:

- Monocle 3
- Slingshot
- PAGA
- Palantir, subject to compatibility with the selected dataset.

Methods will be selected according to their mathematical assumptions, data requirements and suitability for the research question.

## Evaluation Strategy

Trajectory robustness will be evaluated through comparisons of:

- Inferred cell-state ordering.
- Progenitor-to-terminal population relationships.
- Lineage-branch structure.
- Comparable cell-level pseudotime estimates.
- Developmental marker-gene expression trends.

Sampling sensitivity will be investigated through controlled perturbations, including:

- Exclusion of selected developmental stages.
- Downsampling of specific cellular populations.
- Underrepresentation of rare endocrine populations.
- Changes in the number of cells retained during preprocessing.

Pseudotime values from different algorithms will not automatically be treated as directly interchangeable. Comparisons will account for differences in the assumptions and outputs of each method.

## Tools and Technologies

The project will primarily use:

- Python
- R
- Scanpy
- AnnData
- Monocle 3
- Slingshot
- PAGA
- Statistical and graph-based analysis tools
- Git and GitHub for version control and documentation

Specific tools will be selected according to the dataset and analytical requirements.

## Data Sources

The primary dataset under investigation is:

**GSE197064** — Olaniru et al. (2023), *Single-cell transcriptomic and spatial landscapes of the developing human pancreas.*

The dataset contains human fetal pancreatic single-cell transcriptomic data covering multiple developmental stages.

The accompanying spatial transcriptomics dataset, **GSE197317**, may be considered for additional spatial evaluation where appropriate.

Dataset accessions, sample characteristics, experimental design, developmental-stage annotations and available biological replication information will be documented before finalising the analytical design.

## Expected Outputs

- A documented and reproducible single-cell preprocessing workflow.
- Characterisation of pancreatic endocrine cell populations.
- Alternative computational trajectory reconstructions.
- Quantitative comparisons of trajectory agreement.
- Sampling perturbation experiments.
- Visualisations of stable and variable developmental relationships.
- Analysis of transcriptional programmes associated with endocrine differentiation.
- Scientific interpretation and reproducible project documentation.

## Important Scientific Considerations

Computationally inferred developmental trajectories represent hypotheses about potential cellular progression. They do not independently establish actual cellular ancestry.

Agreement between computational methods does not necessarily demonstrate biological truth, while disagreement does not automatically indicate that a method is incorrect.

Interpretation will therefore consider the mathematical assumptions of individual methods, dataset limitations, published developmental biology and experimental lineage-tracing evidence.

The study will also distinguish technical sampling sensitivity from biological variation, particularly when interpreting developmental-stage and cell-population perturbations.

## Project Status

**Current stage:** Dataset acquisition and audit.

The primary dataset, GSE197064, has been downloaded and its initial file integrity checks completed. The next stage involves examining cell-level developmental-stage annotations, sample composition, barcode correspondence and available biological replication information.

The analytical framework remains provisional pending dataset assessment and methodological evaluation.

## Reproducibility

All analytical scripts, research documentation, software environment specifications and generated figures will be organised within this repository.

Raw datasets and large intermediate files will not necessarily be redistributed through GitHub. Their original repositories, accession numbers and acquisition procedures will be documented.

Analytical decisions, exclusions and deviations from the proposed study design will be recorded to support reproducibility.

## Author

Peter Emmanuel

Computational Biology | Bioinformatics | Molecular Biology
