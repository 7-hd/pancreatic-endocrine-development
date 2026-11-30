# 3. Research Question, Hypothesis and Study Aims

## 3.1 Proposed Research Title

**Robustness of Inferred Pancreatic Endocrine Developmental Trajectories Across Computational and Sampling Conditions**

*Provisional title pending literature and dataset feasibility assessment.*

## 3.2 Research Background

Single-cell transcriptomics has enabled the reconstruction of developmental trajectories by identifying transcriptionally related cellular populations and arranging them along inferred developmental progressions.

In pancreatic endocrine development, these approaches have been used to investigate transitions from pancreatic progenitor populations to endocrine progenitors and differentiated hormone-producing cells.

However, trajectory inference depends on several analytical decisions, including cell selection, feature selection, dimensionality reduction, graph construction, root-state assignment and the computational method employed.

The composition of the sampled cellular population may also influence the inferred developmental landscape. Rare transitional populations and terminal endocrine cell types may be particularly sensitive to changes in sampling.

Consequently, two analyses of the same biological system may produce different developmental interpretations depending on their analytical assumptions and input data.

This project proposes to investigate the robustness of computationally inferred pancreatic endocrine developmental trajectories under different methodological and sampling conditions.

## 3.3 Primary Research Question

How sensitive are inferred pancreatic endocrine developmental trajectories to computational method selection, developmental-stage sampling and changes in cellular population composition?

## 3.4 Secondary Research Questions

1. Do different trajectory-inference methods recover consistent developmental relationships between pancreatic endocrine progenitors and differentiated endocrine populations?

2. How does the exclusion of selected developmental stages influence inferred developmental ordering and lineage branching?

3. Are inferred developmental relationships maintained when rare endocrine populations are systematically underrepresented?

4. Which cellular populations and developmental transitions remain consistent across different computational and sampling conditions?

5. Are transcriptional programmes associated with established endocrine lineage identities preserved across alternative trajectory reconstructions?

## 3.5 Working Hypothesis

Inferred pancreatic endocrine developmental trajectories are sensitive to computational and sampling conditions, with the greatest instability potentially occurring in rare transitional populations and lineage branches.

However, developmental relationships supported by strong and consistent transcriptional programmes may remain identifiable across multiple analytical conditions.

## 3.6 General Objective

To evaluate the robustness of computationally inferred pancreatic endocrine developmental trajectories across different trajectory-inference methods and sampling conditions using publicly available single-cell transcriptomic data.

## 3.7 Specific Objectives

1. Characterise pancreatic endocrine progenitor and differentiated endocrine cell populations using single-cell transcriptomic data.

2. Reconstruct potential developmental trajectories using selected computational approaches.

3. Quantify agreement between alternative trajectory reconstructions using appropriate statistical and graph-based measures.

4. Evaluate the effects of developmental-stage exclusion and cellular population perturbation on inferred developmental relationships.

5. Identify stable and unstable transcriptional programmes associated with endocrine differentiation.

6. Interpret the findings in relation to established pancreatic developmental biology and experimental lineage-tracing evidence.

## 3.8 Proposed Analytical Framework

The study will use a computational framework consisting of the following components.

### A. Baseline cellular landscape

- Quality control and preprocessing.
- Cell population identification.
- Annotation of pancreatic progenitor and endocrine populations.
- Identification of established endocrine marker genes.

### B. Trajectory reconstruction

Selected computational methods may include:

- Monocle 3.
- Slingshot.
- PAGA.
- Palantir, subject to compatibility with the selected dataset.

Methods will be selected based on their assumptions, data requirements and suitability for the biological question.

### C. Methodological comparison

Alternative trajectory reconstructions will be evaluated using:

- Agreement in inferred cell-state ordering.
- Consistency of progenitor-to-terminal population relationships.
- Similarity of inferred lineage branching patterns.
- Agreement in developmental gene expression trends.

### D. Sampling perturbation experiments

The baseline analysis will be compared with systematically modified datasets.

Potential perturbations include:

- Exclusion of individual developmental stages.
- Exclusion or downsampling of selected cell populations.
- Underrepresentation of rare endocrine populations.
- Changes in the number of cells retained during preprocessing.

Each perturbation will be compared with the baseline analysis.

### E. Biological interpretation

The stability of inferred developmental relationships will be examined alongside established molecular regulators of pancreatic endocrine development, including NEUROG3, NEUROD1, PAX4, ARX, NKX2-2 and RFX6.

## 3.9 Outcome Measures

The primary outcome will be the consistency of inferred developmental relationships across analytical conditions.

Potential quantitative measures include:

- Rank correlation between comparable cell-level pseudotime estimates.
- Agreement in cell-state ordering.
- Graph or lineage-branch similarity.
- Preservation of known progenitor-to-endocrine transitions.
- Stability of marker gene expression trends.

Comparisons will account for differences in the assumptions and outputs of individual trajectory-inference methods.

Pseudotime values from different algorithms will not automatically be treated as directly interchangeable.

## 3.10 Study Design Considerations

The initial study will focus on publicly available human fetal pancreatic single-cell transcriptomic data.

The proposed primary dataset is GSE197064, generated by Olaniru and colleagues.

Before finalising the analytical design, the following will be evaluated:

1. Availability and completeness of processed expression matrices.
2. Availability of cell-level developmental-stage annotations.
3. Availability of donor-level and sample-level metadata.
4. Representation of endocrine progenitor and differentiated cell populations.
5. Compatibility of the dataset with the selected trajectory-inference methods.
6. Availability of information required for assessing biological replication.

The accompanying spatial transcriptomics dataset, GSE197317, may be considered for independent spatial evaluation where appropriate.

## 3.11 Scope and Limitations

This study will investigate computationally inferred developmental relationships rather than directly experimentally tracing individual cell lineages.

Pseudotime ordering and trajectory graphs will therefore be interpreted as computational representations of potential developmental progression.

The study will also distinguish between technical sampling sensitivity and biological variation.

The interpretation of differences between analytical methods will consider their underlying mathematical assumptions rather than treating agreement or disagreement as direct evidence of biological truth.

## 3.12 Expected Scientific Contribution

The intended contribution is a reproducible evaluation of how computational and sampling decisions influence the reconstruction and interpretation of pancreatic endocrine developmental trajectories.

The study may help identify which inferred developmental relationships are consistently supported by the available transcriptomic evidence and which are sensitive to analytical assumptions.

The final contribution will be determined by the results of the literature review, dataset assessment and completed analyses.

## 3.13 References and Data Sources

1. Olaniru et al. (2023). Single-cell transcriptomic and spatial landscapes of the developing human pancreas.
   https://doi.org/10.1016/j.cmet.2022.11.009

2. GEO accession GSE197064.
   https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197064

3. Olaniru et al. original analysis repository.
   https://github.com/olaniru/human-fetal-pancreas

4. Single-cell trajectory inference and pancreatic endocrine development literature will be expanded during methodological evaluation.

---

**Document status:** Provisional research framework.

**Next stage:** Dataset audit, assessment of biological replication and finalisation of the analytical design.
