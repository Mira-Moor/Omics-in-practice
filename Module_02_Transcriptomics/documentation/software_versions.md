# Software versions and dependencies

## Recorded software and references

| Component | Version or provenance |
|---|---|
| STAR / STARsolo | 2.7.9a (original executable path) |
| Genome assembly | GRCh38 (course STAR index) |
| Index annotation/build | Exact release and generation command not recovered |
| Downstream gene annotation | Course-provided GENCODE v50 reference; gene ID versions may differ from the count matrix |
| R | 4.3.3 (2024-02-29) |
| Operating system | Ubuntu 24.04.5 LTS, x86_64-pc-linux-gnu (64-bit) |
| BLAS | ATLAS libblas.so.3.10.3 |
| LAPACK | 3.11.0 (reported by R; library filename liblapack.so.3.10.3) |

## R package versions recorded in the historical sessions

| Package | Version | Recorded in |
|---|---|---|
| DESeq2 | 1.42.1 | Both sessions |
| apeglm | 1.24.0 | 4d export session |
| Matrix | 1.6-5 | Both sessions |
| data.table | 1.14.10 | Both sessions |
| ggplot2 | 4.0.3 | Both sessions |
| pheatmap | 1.0.13 | Main analysis session |
| ggrepel | 0.9.8 | Main analysis session |
| RColorBrewer | 1.1-3 | Both sessions |
| scales | 1.4.0 | Both sessions |
| SummarizedExperiment | 1.32.0 | Both sessions |
| GenomicRanges | 1.54.1 | Both sessions |
| BiocParallel | 1.36.0 | Both sessions |
| S4Vectors | 0.40.2 | Both sessions |
| IRanges | 2.36.0 | Both sessions |
| BiocGenerics | 0.48.1 | Both sessions |
| Biobase | 2.62.0 | Both sessions |
| MatrixGenerics | 1.14.0 | Both sessions |
| matrixStats | 1.2.0 | Both sessions |
| GenomeInfoDb | 1.38.6 | Both sessions |

BiocManager and the Bioconductor release number were not directly reported in either session; the package versions are consistent with the Bioconductor 3.18 series. The exact apeglm version for the 6h fit is not independently recorded, because its session information was captured before shrinkage. The version above is verified for the 4d export only.

The original STAR command also requires `zcat`. Bash is used to launch it. The original analysis uses a local `R_library` directory when available. Direct R dependencies found in the six scripts are `Matrix`, `data.table`, `DESeq2`, `apeglm`, `ggplot2`, `pheatmap`, `ggrepel`, `RColorBrewer`, and `scales`. `BiocManager` is used by the installer. The original `install_packages.R` only installs a subset and assumes an existing writable `R_library` directory. It is preserved for historical reproducibility.

## Example dependency installation for a new working environment

Prefer R 4.3.3 and a compatible Bioconductor release; compare installed versions against the historical records above. From the downstream directory, create the local library if necessary, then install missing dependencies (the following is an example, not a version lock or an instruction to reinstall working packages):

```r
dir.create("R_library", showWarnings = FALSE)
.libPaths(c(normalizePath("R_library"), .libPaths()))
cran <- c("BiocManager", "Matrix", "data.table", "ggplot2", "pheatmap",
          "ggrepel", "RColorBrewer", "scales")
for (pkg in cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, lib = "R_library", repos = "https://cloud.r-project.org")
  }
}
BiocManager::install(c("DESeq2", "apeglm"), lib = "R_library",
                     ask = FALSE, update = FALSE)
```

If using this local library for the matrix converter, set `R_LIBS_USER` to the absolute downstream `R_library` directory before launching Rscript from the parent BRB-seq directory. Do not reinstall the established course environment just to reproduce documentation.

## Historical session records

- `downstream/results/sessionInfo.txt`: generated near the start of the original main analysis, after its initial library calls; it may not record packages loaded later.
- `downstream/results/sessionInfo_4d_vs_0h.txt`: generated at the end of the original 4d export.

The versions above were transcribed from these two historical session reports. The current plotting environment and the earlier matrix-conversion environment were not separately captured; they should not be assumed identical to the historical fitting environment. This record is not a dependency lockfile, and exact reproducibility across environments has not been verified.
