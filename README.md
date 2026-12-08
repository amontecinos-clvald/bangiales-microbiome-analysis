
# Bangiales Microbiome Analysis

**Microbiome Bioinformatics · Multivariate Statistics · Computational Data Validation**

## Project Overview

An integrated bioinformatics and statistical analysis project investigating host-associated bacterial communities in marine red algae (Bangiales) using 16S rRNA amplicon sequencing.

The project combines sequencing data processing, biological data integration, multivariate statistical modeling, phylogenetic information and computational validation within a scientific analytical workflow.

## Dataset at a Glance

| Metric | Value |
|---|---:|
| Initial biological samples | 128 |
| Final biological samples | 124 |
| Microbial compartments | 2 |
| Host species | 4 |
| Sampling locations | 2 |
| Sampling seasons | 2 |
| Retained sequencing reads | 6,384,200 |
| Amplicon sequence variants (ASVs) | 2,502 |
| Median sequencing depth | 50,766 |
| Abundance matrix dimensions | 124 × 2,502 |
| Audited abundance values | 310,248 |

## Research Objectives

- Characterize bacterial community diversity and composition.
- Evaluate host-associated and environmental sources of microbial community variation.
- Compare endophytic and epiphytic microbial compartments.
- Assess statistical robustness and computational consistency.
- Integrate sequencing, taxonomic, phylogenetic and environmental information.

## Computational Workflow

```mermaid
flowchart TD
    A[Paired-end 16S rRNA reads] --> B[FastQC and MultiQC]
    B --> C[QIIME 2 and DADA2]
    C --> D[ASV abundance table]
    C --> E[Representative sequences]
    E --> F[SILVA taxonomic classification]
    E --> G[SEPP phylogenetic placement]
    D --> H[Phyloseq data integration]
    F --> H
    G --> H
    M[Sample metadata] --> H
    H --> I[Data integrity validation]
    I --> J[Alpha diversity]
    I --> K[Beta diversity]
    I --> L[Multivariate statistical modeling]
    I --> N[Indicator analysis]
    J --> O[Statistical assessment]
    K --> O
    L --> O
    N --> O
    O --> P[Scientific visualization]
```

## Bioinformatics Pipeline

### Sequencing Quality Control

- Paired-end sequencing quality assessment.
- Aggregation of quality control reports.
- Evaluation of read quality and sequence characteristics.
- Preparation of sequencing data for downstream processing.

**Tools:** FastQC, MultiQC, Bash, Linux.

### Sequence Processing

- Amplicon sequence denoising.
- Paired-end read processing.
- Chimera removal.
- ASV inference.
- Construction of microbial abundance tables.

**Tools:** QIIME 2, DADA2.

### Taxonomic and Phylogenetic Processing

- Taxonomic classification using SILVA 138.
- Phylogenetic placement of representative sequences.
- Removal of non-target organellar sequences.
- Integration of bacterial taxonomy and phylogenetic information.

**Tools:** QIIME 2, SILVA, SEPP.

## Biological Data Integration

Integration of heterogeneous biological data into a structured phyloseq object containing:

- ASV abundance matrix.
- Taxonomic classification.
- Rooted bacterial phylogenetic tree.
- Biological and environmental metadata.

Validation procedures address:

- Unique sample and sequence identifiers.
- Correspondence between abundance tables and metadata.
- Consistency between ASV identifiers and phylogenetic tips.
- Missing and non-finite values.
- Non-negative integer abundance counts.
- Sample and feature dimensions.
- Phylogenetic branch-length integrity.

## Statistical Analysis

### Alpha Diversity

- Observed ASV richness.
- Shannon diversity.
- Faith's phylogenetic diversity.
- Compartment-specific linear models.
- Type III permutation-based inference.
- Freedman–Lane permutation procedure.
- Exploratory Kruskal–Wallis and Dunn tests.
- Benjamini–Hochberg multiple-testing correction.

The primary analysis uses non-rarefied abundance data.

### Beta Diversity

- Bray–Curtis dissimilarity.
- Weighted UniFrac.
- Unweighted UniFrac.
- Principal coordinates analysis (PCoA).
- Distance-based redundancy analysis (dbRDA).

### Multivariate Statistical Modeling

- Marginal permutational multivariate analysis of variance (PERMANOVA).
- Permutational analysis of multivariate dispersion (PERMDISP).
- Variation partitioning using adjusted R-squared.
- Hellinger transformation for abundance-based variation partitioning.
- Assessment of host-associated and environmental explanatory variables.

### Indicator Analysis

- Indicator value analysis.
- Microbial associations with host groups.
- Permutation-based significance assessment.

## Computational Validation

A dedicated computational audit was performed to evaluate consistency across historical and updated dataset versions.

| Validation procedure | Verified outcome |
|---|---|
| Final sample dimensions | 124 samples |
| ASV dimensions | 2,502 features |
| Abundance matrix comparison | 310,248 values checked |
| Maximum abundance discrepancy | 0 |
| Historical Bray–Curtis distances reproduced | 3,782 |
| Maximum discrepancy in reproduced distances | 0 |
| Phylogenetic tip correspondence | Complete |
| Missing or invalid abundance values | None detected |

The abundance comparison was conducted between the final dataset and the corresponding sample subset of the historical dataset.

Historical Bray–Curtis distances were reproduced exactly after restricting the comparison to matching sample identifiers.

## Computational Problem Solving

### Dataset Version Control

Historical analytical objects contained different sample configurations. A systematic comparison was performed to establish correspondence between dataset versions and identify the samples retained in the final analytical dataset.

### Distance Matrix Consistency

Historical and updated ecological distance matrices were compared using:

- Sample identifier matching.
- Pairwise distance comparisons.
- Maximum absolute differences.
- Root mean squared error (RMSE).
- Correlation analysis.
- Sample-level discrepancy diagnostics.

The audit identified inconsistencies in alternative historical matrices requiring further investigation of sample identity and data provenance.

### Statistical Output Validation

A modular R-based beta diversity audit was developed and executed to verify:

- Input dataset integrity.
- Marginal PERMANOVA calculations.
- Multivariate dispersion assessment.
- Variation partitioning fractions.
- Structured result export.
- Computational provenance.

The validation workflow records random seeds, permutation settings, input file checksums and software versions.

## Technical Stack

| Domain | Software and Methods |
|---|---|
| Programming | R, Bash |
| Computing Environment | Linux, Windows |
| Quality Control | FastQC, MultiQC |
| Amplicon Bioinformatics | QIIME 2, DADA2 |
| Taxonomy | SILVA 138 |
| Phylogenetic Placement | SEPP |
| Data Integration | phyloseq, dplyr |
| Statistical Computing | vegan, permuco, picante |
| Phylogenetics | ape, phytools |
| Visualization | ggplot2 |
| Computational Validation | Matrix comparisons, integrity assertions, checksums |

## Repository Structure

Planned organization:

```text
bangiales-microbiome-analysis/
├── 01_preprocessing/
├── 02_data_integration/
├── 03_statistical_analysis/
├── 04_validation/
├── 05_visualization/
├── data/
├── figures/
├── docs/
├── tests/
├── .gitignore
└── README.md
```

## Reproducibility

The repository is being organized around modular analytical scripts, explicit computational parameters, documented dependencies and structured outputs.

The beta diversity validation module has been executed against the original research dataset.

Public demonstration datasets and automated tests will be incorporated to support independent evaluation without exposing confidential research data.

## Data Confidentiality

This repository presents selected computational workflows, statistical methods and data validation procedures from an ongoing research project.

Original datasets and unpublished biological findings remain confidential.

## Project Status

- [x] Sequencing data processing
- [x] Taxonomic and phylogenetic integration
- [x] Statistical analysis
- [x] Dataset integrity assessment
- [x] Historical distance matrix validation
- [x] Beta diversity audit execution
- [ ] Public-ready script documentation
- [ ] Demonstration datasets
- [ ] Automated tests
- [ ] Dependency management
- [ ] Public repository release

## Author

**Alejandro Montecinos, PhD**

Marine Biologist | Ecology and Evolution

Scientific Data Analysis · Bioinformatics · Computational Biology

Valdivia, Chile
