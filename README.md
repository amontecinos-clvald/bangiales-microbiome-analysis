
# Bangiales Microbiome Analysis

**Microbiome Bioinformatics | Statistical Computing | Reproducible Data Analysis**

A modular computational workflow for the integration, analysis, validation, and visualization of host-associated microbial communities.

![Language](https://img.shields.io/badge/Language-R-276DC3)
![Bioinformatics](https://img.shields.io/badge/Domain-Bioinformatics-00796B)
![Data](https://img.shields.io/badge/Demo%20data-Synthetic-555555)
![Pipeline](https://img.shields.io/badge/Local%20pipeline-Validated-228B22)

## Table of Contents

- [Project Overview](#project-overview)
- [Technical Highlights](#technical-highlights)
- [Computational Workflow](#computational-workflow)
- [Synthetic Dataset](#synthetic-dataset)
- [Bioinformatics Pipeline](#bioinformatics-pipeline)
- [Statistical Analysis and Visualization](#statistical-analysis-and-visualization)
- [Computational Validation](#computational-validation)
- [Getting Started](#getting-started)
- [Repository Structure](#repository-structure)
- [Technical Stack](#technical-stack)
- [Limitations](#limitations)
- [Data Confidentiality](#data-confidentiality)
- [Project Status](#project-status)
- [Author](#author)

## Project Overview

This repository presents a computational workflow developed in the context of research on bacterial communities associated with marine red algae (Bangiales), using 16S rRNA amplicon sequencing.

The project integrates microbial community bioinformatics, ecological statistics, phylogenetic information, biological metadata, computational quality assurance, and scientific visualization.

Its primary computational objective is to provide a transparent, modular, and reproducible framework for investigating host-associated and environmental sources of microbial community variation.

A fully synthetic demonstration dataset is included to enable independent evaluation of the analytical workflow without requiring access to confidential research data.

All figures and demonstration results presented in this README are derived exclusively from synthetic data.

## Technical Highlights

- Modular R programming and reusable analytical functions.
- Integration of heterogeneous biological datasets.
- Amplicon sequencing data processing and quality control.
- Multivariate statistical modeling.
- Permutation-based statistical inference.
- Phylogenetic diversity analysis.
- Ecological distance matrix computation.
- Statistical effect-size estimation.
- Multiple-testing correction.
- Synthetic data generation.
- Numerical equivalence testing.
- Computational provenance and input checksums.
- Reproducible scientific visualization.

The project emphasizes both scientific methodology and computational reliability.

## Computational Workflow

```mermaid
flowchart TD
    A[Synthetic data generation] --> B[Abundance matrix]
    A --> C[Sample metadata]
    A --> D[Taxonomic classification]
    A --> E[Rooted phylogenetic tree]

    B --> F[Data integration]
    C --> F
    D --> F
    E --> F

    F --> G[Input integrity validation]
    G --> H[Validated phyloseq object]

    H --> I[Alpha diversity]
    H --> J[Beta diversity]
    H --> K[Indicator associations]

    I --> L[Statistical outputs]
    J --> L
    K --> L

    L --> M[Computational audit]
    L --> N[Scientific visualization]

    M --> O[Reproducible analytical outputs]
    N --> O
```

The demonstration workflow separates data generation, data integration, statistical analysis, validation, and visualization into independently executable modules.

The synthetic master script orchestrates data integration and statistical analysis. Visualization is executed through a separate module.

## Synthetic Dataset

The synthetic dataset was generated using a reproducible random seed and a balanced factorial sampling design.

It contains artificial host-associated and environmental abundance patterns that allow the statistical workflow to be evaluated under controlled conditions.

### Dataset at a Glance

| Metric | Value |
|---|---:|
| Synthetic samples | 128 |
| Microbial compartments | 2 |
| Host groups | 4 |
| Sampling locations | 2 |
| Sampling seasons | 2 |
| Replicates per factorial combination | 4 |
| Synthetic ASVs | 200 |
| Synthetic bacterial families | 40 |
| Total simulated sequencing reads | 5,063,512 |
| Median sequencing depth | 37,889 |
| Abundance matrix dimensions | 128 x 200 |
| Audited abundance values | 25,600 |
| Phylogenetic tree tips | 200 |

### Experimental Design

The dataset follows a balanced factorial structure:

**2 compartments x 4 hosts x 2 sites x 2 seasons x 4 replicates = 128 samples**

The two microbial compartments are represented by endophytic and epiphytic sample groups.

All sample identifiers, host labels, taxonomic assignments, abundance values, and phylogenetic relationships are synthetic.

The simulated phylogenetic tree is intended for computational testing rather than biological interpretation.

### Input Files

| File | Description |
|---|---|
| `synthetic_asv_table.csv` | Simulated microbial abundance matrix |
| `synthetic_metadata.csv` | Balanced experimental metadata |
| `synthetic_taxonomy.csv` | Artificial taxonomic classification |
| `synthetic_tree.nwk` | Simulated rooted phylogenetic tree |
| `generate_synthetic_data.R` | Reproducible data generation script |

All demonstration inputs are available in [`data/synthetic/`](data/synthetic/).

## Bioinformatics Pipeline

The original research workflow includes sequencing quality control, amplicon processing, taxonomic classification, and phylogenetic placement.

These upstream procedures provide the scientific context for the downstream analytical modules.

### Sequencing Quality Control

- Paired-end sequencing quality assessment.
- Aggregation of sequencing quality reports.
- Evaluation of sequence quality and read characteristics.

**Tools:** FastQC, MultiQC, Bash, Linux.

### Sequence Processing

- Amplicon sequence denoising.
- Paired-end read processing.
- Chimera removal.
- Amplicon sequence variant inference.
- Microbial abundance table construction.

**Tools:** QIIME 2, DADA2.

### Taxonomic and Phylogenetic Processing

- Taxonomic classification using SILVA 138.
- Phylogenetic placement of representative sequences.
- Removal of non-target organellar sequences.
- Integration of microbial taxonomy and phylogenetic information.

**Tools:** QIIME 2, SILVA, SEPP.

The synthetic demonstration begins with prepared abundance, metadata, taxonomy, and phylogenetic inputs. It does not simulate raw sequencing reads or rerun the upstream amplicon processing workflow.

## Biological Data Integration

The integration module constructs a validated phyloseq object containing:

- ASV abundance matrix.
- Taxonomic classification.
- Rooted phylogenetic tree.
- Sample metadata.

Input validation includes:

- Unique sample and feature identifiers.
- Correspondence between abundance and metadata identifiers.
- Correspondence between ASVs and phylogenetic tree tips.
- Non-negative integer abundance counts.
- Detection of missing and non-finite values.
- Positive sample sequencing depths.
- Phylogenetic branch-length integrity.
- Exact abundance conservation during object construction.

The module exports the integrated object, validation results, input checksums, and session information.

## Statistical Analysis and Visualization

### 1. Alpha Diversity

Microbial alpha diversity is evaluated using:

- Observed ASV richness.
- Shannon diversity.
- Faith's phylogenetic diversity.
- Compartment-specific additive statistical models.
- Type III permutation-based inference.
- Freedman-Lane permutation procedure.
- Exploratory Kruskal-Wallis and Dunn tests.
- Benjamini-Hochberg multiple-testing correction.

The primary analysis uses non-rarefied abundance data.

Repeated rarefaction is included as a sensitivity analysis to assess the stability of diversity rankings under standardized sequencing depth.

![Alpha diversity](docs/assets/Figure_01_Alpha_diversity.png)

**Figure 1.** Alpha diversity across synthetic host groups and microbial compartments. Boxplots represent the distribution of diversity estimates, while individual points represent synthetic samples.

### 2. Beta Diversity and Community Structure

The broader research workflow includes:

- Bray-Curtis dissimilarity.
- Weighted UniFrac.
- Unweighted UniFrac.
- Principal coordinates analysis (PCoA).
- Distance-based redundancy analysis (dbRDA).

The executable synthetic demonstration focuses on Bray-Curtis dissimilarity calculated from relative abundance data.

Principal coordinates analysis is performed independently for each microbial compartment, using the Lingoes correction to address non-Euclidean distances.

![Bray-Curtis PCoA](docs/assets/Figure_02_Bray_Curtis_PCoA.png)

**Figure 2.** Bray-Curtis principal coordinates analysis of synthetic microbial communities. Colors represent host groups and symbols represent sampling locations. Independently calculated ordination coordinates are not directly comparable between compartments.

### 3. Multivariate Statistical Modeling

The statistical workflow evaluates microbial community variation using:

- Marginal permutational multivariate analysis of variance (PERMANOVA).
- Permutational analysis of multivariate dispersion (PERMDISP).
- Compartment-specific statistical models.
- Host-associated and environmental explanatory variables.
- Permutation-based significance assessment.

The additive model evaluates host, site, and season as explanatory factors.

PERMDISP is used to assess differences in within-group multivariate dispersion that may affect the interpretation of PERMANOVA.

![PERMANOVA effect sizes](docs/assets/Figure_03_PERMANOVA.png)

**Figure 3.** Marginal PERMANOVA effect sizes for host, site, and season in the synthetic dataset. Marginal R-squared values are conditional on the other model terms and should not be interpreted as additive fractions.

### 4. Variation Partitioning

Variation partitioning is performed on Hellinger-transformed microbial abundance data.

The analysis separates community variation into:

- Pure host-associated variation.
- Pure environmental variation.
- Shared variation.
- Residual variation.

Environmental variables include sampling site and season.

Adjusted R-squared fractions are retained without truncating negative estimates.

![Variation partitioning](docs/assets/Figure_04_Variation_partitioning.png)

**Figure 4.** Variation partitioning of synthetic microbial community composition. Negative adjusted fractions are retained for statistical transparency and do not represent biologically negative variance.

### 5. Indicator Associations

Indicator analysis evaluates microbial associations with synthetic host groups.

The workflow includes:

- ASV-level indicator analysis.
- Family-level taxonomic aggregation.
- Generalized indicator value statistics (IndVal.g).
- Permutation-based significance assessment.
- Benjamini-Hochberg multiple-testing correction.
- Configurable maximum association order.
- Abundance conservation checks during taxonomic aggregation.

![Indicator associations](docs/assets/Figure_05_Indicator_associations.png)

**Figure 5.** Significant family-level indicator associations after multiple-testing correction. Point size represents the IndVal.g statistic and color represents the adjusted p-value.

The synthetic demonstration recovered the eight intentionally host-associated families in both microbial compartments, corresponding to 16 expected compartment-specific associations.

Two additional significant associations were detected in the endophytic compartment.

These results illustrate the behavior of the analytical workflow under simulated conditions and do not constitute biological findings.

## Computational Validation

Computational quality assurance is a central component of the project.

Validation procedures are embedded within the analytical modules to detect inconsistent inputs, invalid values, identifier mismatches, and discrepancies in numerical outputs.

### Synthetic Pipeline Validation

| Validation procedure | Verified outcome |
|---|---|
| Sample dimensions | 128 samples |
| ASV dimensions | 200 features |
| Abundance values audited | 25,600 |
| Maximum integration abundance discrepancy | 0 |
| Phylogenetic tip correspondence | Complete |
| Invalid abundance values | None detected |
| Bray-Curtis distances per compartment | 2,016 |
| Family-level aggregation | 40 families |
| Maximum aggregation abundance discrepancy | 0 |
| Master pipeline validation stages | 6/6 passed |
| Master pipeline output files | 46 |
| Visualization output files | 19 |
| Visualization equivalence checks | 7/7 passed |
| Visual inspection | 5/5 figures reviewed |

These results were obtained during local execution of the synthetic workflow.

### Numerical Equivalence

Updated analytical modules were compared against previously validated outputs.

Validation procedures included:

- Sample identifier and ordering checks.
- Pairwise distance comparisons.
- Maximum absolute numerical differences.
- Statistical effect-size comparisons.
- Permutation result comparisons.
- Variation partitioning fraction comparisons.
- Indicator statistic comparisons.
- Adjusted significance comparisons.

The final visualization module passed seven equivalence checks against its previous version using a numerical tolerance of 1e-10.

Graphical refinements did not alter the statistical data represented in the figures.

### Historical Dataset Validation

Additional computational audits were performed on historical versions of the original research dataset.

These procedures addressed:

- Dataset version inconsistencies.
- Sample identity reconciliation.
- Abundance matrix correspondence.
- Historical distance matrix reproduction.
- Statistical output consistency.

The original research data and associated biological results are not required to execute the synthetic demonstration.

### Computational Provenance

The workflow records:

- Random seeds.
- Permutation settings.
- Input file MD5 checksums.
- Analytical script checksums.
- Software and package versions.
- Session information.
- Structured validation reports.

This approach supports traceability and facilitates the identification of computational discrepancies.

## Getting Started

### 1. Obtain the Repository

Clone the repository using Git:

```bash
git clone https://github.com/amontecinos-clvald/bangiales-microbiome-analysis.git
cd bangiales-microbiome-analysis
```

Alternatively, download the repository as a ZIP archive from GitHub.

Repository access permissions apply while the project remains private.

### 2. Install R Dependencies

The synthetic demonstration requires R and the following packages.

Install the CRAN dependencies:

```r
install.packages(c(
  "ape",
  "vegan",
  "picante",
  "permuco",
  "permute",
  "rstatix",
  "indicspecies",
  "ggplot2",
  "patchwork",
  "dplyr",
  "tidyr",
  "scales"
))
```

Install phyloseq through Bioconductor:

```r
if (!requireNamespace(
  "BiocManager",
  quietly = TRUE
)) {
  install.packages("BiocManager")
}

BiocManager::install("phyloseq")
```

RStudio is optional but provides a convenient environment for interactive execution.

### 3. Set the Working Directory

Open R or RStudio and set the working directory to the repository root.

```r
getwd()
```

The working directory should contain:

```text
run_synthetic_analysis.R
02_data_integration/
03_statistical_analysis/
05_visualization/
data/
```

### 4. Run the Synthetic Analysis

The synthetic dataset is already included in the repository.

Execute the master analysis script:

```r
source("run_synthetic_analysis.R")

demo <- run_synthetic_analysis(
  project_dir = ".",
  output_dir = "outputs/synthetic_demo_v01",
  alpha_nperm = 999L,
  beta_nperm = 999L,
  indval_nperm = 999L,
  rarefaction_depth = 10000L,
  rarefaction_repeats = 20L
)
```

Use a new output directory for subsequent runs to avoid overwriting previous analytical outputs.

The demonstration uses 999 permutations and 20 rarefaction repetitions to reduce execution time.

Warnings concerning low permutation counts may be generated by the alpha diversity module under these demonstration settings.

More intensive permutation and rarefaction settings should be selected according to the objectives and requirements of a final research analysis.

### 5. Generate Figures

After successful completion of the master analysis, execute the visualization module:

```r
source(
  "05_visualization/plot_synthetic_results.R"
)

visualization_demo <- plot_synthetic_results(
  input_dir = "outputs/synthetic_demo_v01",
  output_dir = "outputs/synthetic_demo_v01/05_figures",
  dpi = 300L
)
```

The module exports five figures in both PNG and vector PDF formats.

### 6. Inspect Analytical Outputs

The combined workflow produces the following output structure:

```text
outputs/synthetic_demo_v01/
├── 01_integration/
├── 02_alpha/
├── 03_beta/
├── 04_indval/
├── 05_figures/
├── package_versions.csv
├── pipeline_output_audit.csv
├── pipeline_provenance.txt
├── pipeline_summary.csv
└── script_checksums.csv
```

The validated local demonstration generated:

| Output category | Files |
|---|---:|
| Data integration | 5 |
| Alpha diversity | 18 |
| Beta diversity | 9 |
| Indicator associations | 9 |
| Pipeline audit and provenance | 5 |
| Visualization and graphical audit | 19 |
| **Total** | **65** |

Analytical outputs include CSV tables, RDS objects, statistical summaries, graphical files, validation reports, and computational provenance.

Generated outputs are intended to remain local rather than being committed to the repository.

## Repository Structure

```text
bangiales-microbiome-analysis/
├── 01_preprocessing/
├── 02_data_integration/
│   ├── build_phyloseq.R
│   └── build_synthetic_phyloseq.R
├── 03_statistical_analysis/
│   ├── alpha_diversity.R
│   ├── beta_diversity.R
│   └── indicator_species_analysis.R
├── 04_validation/
├── 05_visualization/
│   └── plot_synthetic_results.R
├── data/
│   └── synthetic/
│       ├── generate_synthetic_data.R
│       ├── synthetic_asv_table.csv
│       ├── synthetic_metadata.csv
│       ├── synthetic_taxonomy.csv
│       └── synthetic_tree.nwk
├── docs/
│   └── assets/
│       ├── Figure_01_Alpha_diversity.png
│       ├── Figure_02_Bray_Curtis_PCoA.png
│       ├── Figure_03_PERMANOVA.png
│       ├── Figure_04_Variation_partitioning.png
│       └── Figure_05_Indicator_associations.png
├── run_synthetic_analysis.R
├── .gitignore
└── README.md
```

This structure highlights the principal components of the reproducible synthetic workflow. Additional research-specific scripts may be present within individual directories.

## Technical Stack

| Domain | Software and Methods |
|---|---|
| Programming | R, Bash |
| Computing environments | Linux, Windows |
| Version control | Git, GitHub |
| Sequencing quality control | FastQC, MultiQC |
| Amplicon bioinformatics | QIIME 2, DADA2 |
| Taxonomic classification | SILVA 138 |
| Phylogenetic placement | SEPP |
| Data integration | phyloseq |
| Data manipulation | dplyr, tidyr |
| Ecological statistics | vegan |
| Permutation-based modeling | permuco, permute |
| Phylogenetic diversity | picante, ape |
| Nonparametric statistics | rstatix |
| Indicator analysis | indicspecies |
| Scientific visualization | ggplot2, patchwork, scales |
| Computational validation | Assertions, matrix comparisons, numerical equivalence, MD5 checksums |
| Reproducibility | Random seeds, modular scripts, structured outputs, computational provenance |

## Limitations

- Synthetic data are designed for computational demonstration and do not reproduce the complete complexity of natural microbial communities.
- The simulated phylogenetic tree is not intended to represent evolutionary relationships among real bacterial taxa.
- The demonstration begins with prepared biological data objects rather than raw sequencing reads.
- Demonstration permutation settings are intended for efficient execution.
- The synthetic analysis uses additive models and does not explicitly evaluate all factorial interactions.
- Package versions are recorded during execution, but a fully locked dependency environment has not yet been implemented.
- Validation has been performed locally; independent execution from a clean repository checkout remains pending.
- Dedicated continuous integration and automated regression testing have not yet been implemented.

## Data Confidentiality

This repository documents selected computational methods developed in the context of an ongoing scientific research project.

The demonstration dataset and all README figures are synthetic.

Original sequencing data, unpublished biological findings, and confidential research metadata are not part of the intended public demonstration.

Repository contents and version history must be reviewed before public release.

## Project Status

- [x] Sequencing data processing workflow
- [x] Synthetic dataset generation
- [x] Biological data integration
- [x] Alpha diversity analysis
- [x] Beta diversity analysis
- [x] Indicator association analysis
- [x] Modular master analysis script
- [x] Local end-to-end pipeline validation
- [x] Computational provenance
- [x] Numerical equivalence validation
- [x] Scientific visualization
- [x] Repository documentation
- [ ] Independent clean-checkout validation
- [ ] Locked dependency environment
- [ ] Automated regression tests
- [ ] Continuous integration
- [ ] Final confidentiality audit
- [ ] Public repository release

## Author

**Alejandro Montecinos, PhD**

Marine Biologist | Ecology and Evolution

Scientific Data Analysis | Bioinformatics | Computational Biology

Valdivia, Chile

[GitHub Profile](https://github.com/amontecinos-clvald)
