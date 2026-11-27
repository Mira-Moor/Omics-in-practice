# Software and dependencies

Recorded from the local Module 4A `sessionInfo_final.txt` supplied during the analysis review. This is a selected environment record, not a complete dependency lockfile or a fresh installation test. The final script also writes its own runtime `sessionInfo()` to the local output directory.

- R 4.6.2 (2026-10-29), x86_64-apple-darwin20, macOS Tahoe 26.7.3.

| Package | Recorded version | Role |
|---|---|---|
| tidyverse | 2.0.0 | Data handling and visualisation |
| dplyr | 1.2.1 | Data transformation |
| readr | 2.2.0 | Delimited text I/O |
| ggplot2 | 4.0.4 | Plotting |
| tibble | 3.3.1 | Tables |
| DEP | 1.7.1 | Preparation, normalisation and imputation |
| SummarizedExperiment | 1.42.0 | Assay and metadata container |
| limma | 3.68.5 | Differential abundance modelling |
| vsn | 3.80.0 | Variance-stabilising normalisation and QC |
| pcaMethods | 2.4.0 | Imputation dependency |
| imputeLCMD | 2.1 | DEP imputation dependency |
| ggrepel | 0.9.8 | Plot labels |
| BiocManager | 1.30.27 | Bioconductor package management |

Install compatible versions in a separate R environment if needed. The following is an installation outline, **not** a version-pinned installer; it has not been executed as a clean environment test:

```r
install.packages(c("BiocManager", "tidyverse", "ggrepel"))
BiocManager::install(c("DEP", "SummarizedExperiment", "limma", "vsn"))
```

DEP and Bioconductor dependencies should be resolved using the appropriate compatible repositories. If the recorded DEP version is not available in the chosen repository, obtain the authorised course installation instructions or exact package source. Do not change versions in the working environment solely for the public copy.
