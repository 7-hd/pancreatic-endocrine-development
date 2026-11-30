# 2. Critical Literature Review: Single-Cell Fate Mapping in Pancreatic Endocrine Development

## 2.1 Introduction

Understanding pancreatic endocrine development requires investigating how initially less specialised progenitor populations progressively acquire distinct endocrine identities.

Historically, pancreatic development was investigated through genetic lineage tracing, histological examination, gene expression studies and experimental manipulation of developmental signalling pathways.

The emergence of single-cell RNA sequencing (scRNA-seq) has expanded these approaches by enabling the identification of transcriptionally distinct cell populations and intermediate developmental states.

More recently, the integration of single-cell transcriptomics with chromatin accessibility, spatial transcriptomics and live-cell imaging has provided additional opportunities to investigate the molecular and cellular mechanisms underlying endocrine differentiation.

This review examines key studies that have contributed to current understanding of pancreatic endocrine cell fate decisions, with particular attention to their experimental approaches, findings and limitations.

## 2.2 Early Studies of Pancreatic Progenitor Fate

### 2.2.1 Defining lineage potential and fate behaviour of precursors during pancreas development (2018)

This study combined clonal tracing, whole-mount tissue reconstruction, proliferation analysis and single-cell transcriptional profiling to investigate pancreatic progenitor behaviour during organogenesis.

The researchers demonstrated that pancreatic morphogenesis involves progressive restriction of progenitor cell potential, alongside tissue expansion and remodelling.

Their findings provided evidence for the contribution of duct-associated progenitors to endocrine development and helped establish a framework for understanding the relationship between progenitor organisation and pancreatic lineage specification.

**Methodological significance**

The combination of clonal tracing and transcriptomic profiling is particularly important because it connects molecular characteristics with experimentally observed lineage behaviour.

Unlike computational trajectory reconstruction alone, clonal tracing provides direct experimental evidence about the descendants of labelled progenitor cells.

**Relevance to this project**

This study highlights why transcriptional similarity should not automatically be interpreted as proof of cellular ancestry.

Reference:

- Defining Lineage Potential and Fate Behavior of Precursors during Pancreas Development (2018).
- DOI: https://doi.org/10.1016/j.devcel.2018.04.009

## 2.3 Single-Cell Reconstruction of Pancreatic Development

### 2.3.1 Defining multistep cell fate decision pathways during pancreatic development at single-cell resolution (2019)

This study investigated pancreatic development using scRNA-seq from genetically labelled mouse pancreatic cells collected at multiple embryonic stages.

The researchers characterised intermediate progenitor populations and investigated the transcriptional programmes associated with endocrine and exocrine lineage specification.

An important contribution was the identification of early molecular programmes associated with alpha- and beta-cell lineage allocation.

The study also investigated the contribution of signalling pathways, including ERK signalling, to endocrine differentiation.

**Methodological significance**

The study demonstrated how single-cell transcriptomics can reveal intermediate cellular states that may be difficult to distinguish using conventional tissue-level approaches.

However, the experimental design also relied on genetically modified reporter mouse strains and selected cell populations.

Consequently, the resulting cellular landscape was influenced by the populations enriched during experimental isolation.

**Relevance to this project**

This work establishes an important reference for identifying endocrine progenitor states and evaluating developmental trajectories.

Reference:

- Defining multistep cell fate decision pathways during pancreatic development at single-cell resolution (2019).
- DOI: https://doi.org/10.15252/embj.2018100164

### 2.3.2 Comprehensive single-cell mRNA profiling reveals a detailed roadmap for pancreatic endocrinogenesis (2019)

This study used a Neurogenin 3 reporter mouse model to investigate endocrine progenitor populations during pancreatic development.

By analysing thousands of individual pancreatic cells, the researchers identified distinct developmental stages associated with endocrine specification and differentiation.

The work provided a detailed transcriptional description of Ngn3-low progenitors, Ngn3-high precursors, FEV-positive endocrine populations and differentiated hormone-producing cells.

An important contribution was the identification of genes displaying expression patterns associated with endocrine progenitor progression and lineage allocation.

**Methodological significance**

The use of genetically labelled cells enabled the investigation of transient endocrine progenitor populations that might otherwise be difficult to identify in conventional single-cell datasets.

**Relevance to this project**

This study provides a useful reference for evaluating NEUROG3-associated developmental states and selecting candidate marker genes.

Reference:

- Comprehensive single cell mRNA profiling reveals a detailed roadmap for pancreatic endocrinogenesis (2019).
- PMID: 31160421
- https://pubmed.ncbi.nlm.nih.gov/31160421/

## 2.4 Sequential Endocrine Progenitor States and Lineage Allocation

### 2.4.1 Sequential progenitor states mark the generation of pancreatic endocrine lineages in mice and humans (2021)

Yu and colleagues investigated the developmental progression of pancreatic endocrine progenitors using multiple genetically labelled mouse models and single-cell transcriptomic approaches.

The study identified sequential endocrine progenitor states and proposed a model in which different progenitor states contribute to the generation of distinct endocrine lineages.

The researchers also investigated human pancreatic endocrine development and identified broad similarities alongside differences between human and mouse developmental programmes.

An important finding was that the proportions of endocrine populations and the associated transcriptional regulatory networks differed between species.

**Methodological significance**

The study combined high-sensitivity single-cell approaches with droplet-based scRNA-seq datasets.

This was particularly important because some endocrine populations and transitional states are relatively rare and may be difficult to characterise using conventional droplet-based approaches alone.

The researchers also demonstrated how gene co-expression networks could improve the classification and interpretation of cell populations in droplet-based datasets.

**Limitations and considerations**

The inferred developmental relationships still require careful interpretation. Transcriptomic ordering and RNA velocity provide computational evidence about potential developmental progression, but they do not independently establish physical lineage relationships.

Furthermore, differences in experimental systems and cell enrichment strategies can influence the observed cellular composition.

**Relevance to this project**

This is one of the most important studies for our project. It provides a framework for evaluating endocrine progenitor heterogeneity, developmental branching and species-specific differences.

Reference:

- Yu et al. (2021). Sequential progenitor states mark the generation of pancreatic endocrine lineages in mice and humans.
- DOI: https://doi.org/10.1038/s41422-021-00486-w

## 2.5 Human Pancreatic Development and Spatial Transcriptomics

### 2.5.1 Single-cell transcriptomic and spatial landscapes of the developing human pancreas (2023)

Olaniru and colleagues investigated human fetal pancreatic development using single-cell RNA sequencing and spatial transcriptomics.

The study examined pancreatic tissue collected across multiple developmental stages, including 12, 13, 14, 15, 18, 19 and 20 post-conception weeks.

The integration of scRNA-seq and spatial transcriptomics enabled the investigation of both cellular transcriptional identities and their spatial organisation within developing pancreatic tissue.

**Methodological significance**

This work is particularly valuable because it connects cell-type identification with spatial tissue organisation.

Single-cell transcriptomics can identify transcriptionally distinct cell populations, but dissociation of tissue removes information about their original physical locations.

Spatial transcriptomics provides an additional dimension by retaining information about the location of gene expression within tissue sections.

**Limitations and considerations**

Spatial transcriptomics does not necessarily provide the same single-cell resolution as conventional scRNA-seq. In particular, the interpretation of gene expression within spatial spots must account for the possibility that multiple cells contribute to a single measurement.

Additionally, developmental comparisons must consider differences in gestational age, donor composition and sample processing.

**Relevance to this project**

This dataset provides an attractive starting point for investigating human endocrine development and potentially evaluating whether inferred transcriptional states correspond to spatially organised cellular populations.

Reference:

- Olaniru et al. (2023). Single-cell transcriptomic and spatial landscapes of the developing human pancreas.
- DOI: https://doi.org/10.1016/j.cmet.2022.11.009

Data accessions:

- scRNA-seq: GSE197064
- Spatial transcriptomics: GSE197317

## 2.6 Integrating Transcriptomics with Chromatin Accessibility

### 2.6.1 Single-cell transcriptome and accessible chromatin dynamics during endocrine pancreas development (2022)

This study combined single-cell transcriptomic analysis with chromatin accessibility profiling to investigate the regulatory mechanisms associated with endocrine pancreatic differentiation.

The researchers examined transcriptional and chromatin-associated changes during the emergence of endocrine cell populations.

Their findings provided evidence for distinct transcription factor regulatory programmes associated with alpha-, beta- and delta-cell differentiation.

The study also proposed that NEUROG3 may function as a pioneer transcription factor during endocrine lineage specification.

**Methodological significance**

This work illustrates an important limitation of transcriptome-only analysis.

Gene expression measurements reveal which genes are being transcribed, but they do not directly establish which regulatory DNA elements are accessible or which transcription factors are actively interacting with them.

Chromatin accessibility data provide complementary information about the regulatory landscape.

**Relevance to this project**

This study provides a basis for identifying candidate regulatory mechanisms and considering how transcriptional trajectories might be interpreted alongside chromatin-associated evidence.

Reference:

- Single-cell transcriptome and accessible chromatin dynamics during endocrine pancreas development (2022).
- https://pmc.ncbi.nlm.nih.gov/articles/PMC9245718/

## 2.7 Dynamic NEUROG3 Expression and Endocrine Differentiation

### 2.7.1 Integrating single-cell imaging and RNA sequencing datasets links differentiation and morphogenetic dynamics of human pancreatic endocrine progenitors (2023)

Beydag-Tasöz and colleagues investigated the relationship between NEUROG3 expression dynamics and endocrine differentiation in human pancreatic developmental models.

The study combined live-cell imaging with single-cell transcriptomic information to investigate how differences in NEUROG3 expression relate to cellular behaviour.

The researchers observed heterogeneous NEUROG3 expression levels and demonstrated that both relatively low and high expression peaks could be associated with differentiation into hormone-expressing cells.

They also identified a role for KLK12 in cellular motility around the onset of NEUROG3 expression.

**Methodological significance**

This work is particularly important because it connects static transcriptomic measurements with dynamic cellular behaviour.

Conventional scRNA-seq captures individual cells at particular sampling times. It does not directly observe the continuous behaviour of a cell as it changes developmental state.

Live imaging provides complementary experimental information.

**Relevance to this project**

The study highlights the importance of considering temporal dynamics when interpreting endocrine differentiation and cautions against treating a single NEUROG3 expression measurement as a complete representation of endocrine commitment.

Reference:

- Beydag-Tasöz et al. (2023).
- DOI: https://doi.org/10.1016/j.devcel.2023.07.019

## 2.8 Comparative Summary of Existing Research

The reviewed studies demonstrate substantial progress in understanding pancreatic endocrine development.

| Research area | Existing contribution | Remaining analytical consideration |
|---|---|---|
| Progenitor fate | Experimental lineage tracing and precursor analysis | Integrating lineage evidence with transcriptional states |
| Endocrine specification | Identification of NEUROG3-associated progenitors | Characterising heterogeneous transitional states |
| Endocrine lineage allocation | Reconstruction of potential alpha, beta and other endocrine pathways | Assessing the robustness of inferred branching |
| Human development | Identification of developmental cell populations | Evaluating donor and developmental-stage effects |
| Spatial organisation | Mapping gene expression within developing tissue | Connecting spatial identity with inferred developmental states |
| Gene regulation | Identification of transcription factor programmes and accessible chromatin | Distinguishing gene expression from actual regulatory activity |
| Dynamic differentiation | Integration of live imaging and transcriptomics | Relating static computational trajectories to observed cellular behaviour |

## 2.9 Preliminary Research Gap Assessment

The literature demonstrates that pancreatic endocrine cell differentiation has already been investigated using several complementary experimental and computational approaches.

Consequently, reproducing established cell clustering and pseudotime analyses would provide limited additional scientific contribution.

However, several analytical questions remain suitable for further investigation.

### Potential research directions

**1. Robustness of inferred endocrine developmental trajectories**

Investigate whether different trajectory reconstruction methods produce consistent developmental relationships when applied to the same pancreatic single-cell dataset.

**2. Transcriptional programmes associated with lineage branching**

Investigate whether candidate transcription factors and gene expression programmes associated with endocrine lineage allocation remain consistent across different developmental stages.

**3. Integration of developmental trajectories with spatial information**

Investigate whether transcriptionally defined endocrine progenitor and differentiated cell populations show spatial patterns consistent with their inferred developmental states.

**4. Human-specific endocrine differentiation programmes**

Investigate which aspects of endocrine differentiation are conserved between human and mouse development and which show species-specific transcriptional patterns.

These are preliminary research opportunities rather than established knowledge gaps. Their novelty and feasibility must be assessed through a more detailed examination of existing publications and datasets.

## 2.10 Preliminary Research Direction

The current literature suggests that a useful computational investigation could focus on the robustness and biological interpretation of inferred pancreatic endocrine developmental trajectories.

Rather than assuming that a single trajectory reconstruction method accurately represents developmental lineage relationships, the project could compare alternative computational approaches and evaluate their agreement.

This could involve:

- Identifying endocrine progenitor and differentiated cell populations.
- Reconstructing developmental trajectories using more than one computational method.
- Comparing inferred lineage branching patterns.
- Evaluating the expression of established endocrine lineage regulators.
- Examining developmental-stage and donor-associated variation.
- Where appropriate, evaluating the spatial context of inferred cellular states.

The final research question will be refined after evaluating dataset quality, metadata availability and the specific limitations of existing studies.

## 2.11 References

1. Defining Lineage Potential and Fate Behavior of Precursors during Pancreas Development (2018).
   https://doi.org/10.1016/j.devcel.2018.04.009

2. Defining multistep cell fate decision pathways during pancreatic development at single-cell resolution (2019).
   https://doi.org/10.15252/embj.2018100164

3. Comprehensive single cell mRNA profiling reveals a detailed roadmap for pancreatic endocrinogenesis (2019).
   https://pubmed.ncbi.nlm.nih.gov/31160421/

4. Yu et al. (2021). Sequential progenitor states mark the generation of pancreatic endocrine lineages in mice and humans.
   https://doi.org/10.1038/s41422-021-00486-w

5. Single-cell transcriptome and accessible chromatin dynamics during endocrine pancreas development (2022).
   https://pmc.ncbi.nlm.nih.gov/articles/PMC9245718/

6. Olaniru et al. (2023). Single-cell transcriptomic and spatial landscapes of the developing human pancreas.
   https://doi.org/10.1016/j.cmet.2022.11.009

7. Beydag-Tasöz et al. (2023). Integrating single-cell imaging and RNA sequencing datasets links differentiation and morphogenetic dynamics of human pancreatic endocrine progenitors.
   https://doi.org/10.1016/j.devcel.2023.07.019

---

**Document status:** Preliminary critical literature review.

**Next stage:** Dataset evaluation, research gap refinement and finalisation of the study design.
