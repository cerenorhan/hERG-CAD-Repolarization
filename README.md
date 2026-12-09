# hERG-CAD-Repolarization

## Overview

This repository contains the statistical analysis and
figure-generation code developed to investigate KCNH2
K897T polymorphism, hERG1a/hERG1b expression and ventricular
repolarisation in coronary artery disease (CAD).

The repository is intended to support methodological
transparency and computational reproducibility.

## Analytical workflow

The workflow comprises the following analytical components:

1. Data inventory and preprocessing
2. Missing data and repeated-record assessment
3. Clinical data quality control
4. Electrocardiographic quality control
5. Genotype quality control
6. Gene expression quality control
7. Expression source verification
8. Baseline characteristics
9. Differential isoform expression
10. Relative isoform balance
11. Genetic association analyses
12. Genotype-expression associations
13. QT/QTc phenotype analyses
14. Molecular-clinical associations
15. Integrated regression models
16. Integrated interaction models
17. Sensitivity and robustness analyses
18. Bootstrap internal validation

## Repository structure

- R/analysis/: Data preparation and statistical analysis
- R/figures/: Individual figure-generation scripts
- R/shared/: Shared analytical functions
- config/: Analysis configuration
- environment/: Software and package specifications
- data/: Restricted data access documentation
- docs/: Analytical documentation
- Dockerfile: Containerised computational environment
- renv.lock: R package environment specifications

## Computational environment

The computational workflow was developed using R and
a Docker-based analytical environment.

The Dockerfile and recorded package specifications
are provided to document the software environment
used for the analyses.

## Figure generation

Individual figure-generation scripts are provided
rather than scripts for assembling the composite
multi-panel figures submitted with the manuscript.

## Data availability

Individual-level study data are not publicly available
due to patient confidentiality.

No original or processed participant-level datasets
are included in this repository.

Data access may be requested from the corresponding
author upon reasonable request, subject to applicable
ethical and institutional requirements.

## Code availability

The statistical analysis scripts, quality-control
workflows, regression models, sensitivity analyses,
bootstrap validation and figure-generation code are
provided in this repository.

Full reproduction of the original analyses requires
authorised access to the restricted study data.
