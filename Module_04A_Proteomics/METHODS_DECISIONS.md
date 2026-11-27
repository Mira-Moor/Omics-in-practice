# Module 4A — Methods and analytical decisions

## Experimental contrast and preparation

The input is a processed protein-group intensity table from the course. The script compares the drug condition with the DMSO control after four days, using three supplied samples per condition. Sample labels and replicate indices are explicitly defined in the script. `DEP::make_unique` uses `Genes` and `Protein.Group` (semicolon-delimited identifiers), followed by `DEP::make_se` to create the log2-scale SummarizedExperiment. Protein groups must have at least two observed values in **each** condition. All six samples are retained.

The analysis starts with the supplied processed table. Upstream mass-spectrometry processing, prior normalisation, biological independence and any experimental pairing must be confirmed from the course metadata before making stronger methodological claims. The current model treats the two conditions as independent groups and does not include a pairing or batch term.

## Normalisation and quality control

Variance-stabilising normalisation (`DEP::normalize_vsn`) is retained for consistency with the course workflow. The missing-value mask is preserved. Intensity distributions, mean–SD relationships, sample missingness and normalisation shifts are recorded. Primary PCA uses the complete-case VSN matrix, with samples as observations, centring enabled and scaling disabled. A PCA on the imputed matrix is generated as a sensitivity check. PCA is descriptive and is not used as an automatic sample-exclusion rule.

## Primary differential abundance model

Fit a two-group limma linear model on observed VSN-normalised intensities, using a no-intercept condition design (`~ 0 + condition`) and the contrast `drug - DMSO`. Apply empirical Bayes moderation with `limma::eBayes` and Benjamini–Hochberg correction across the tested protein groups. Missing observations remain missing in the primary fit. The script validates that the fitted contrast matches the difference between group means of observed VSN intensities.

Call an increase when BH-adjusted p is strictly below 0.05 and the VSN difference is strictly greater than 1; call a decrease when BH-adjusted p is strictly below 0.05 and the VSN difference is strictly less than -1. All other finite results are classified as not significant under this joint criterion. The model also exports nominal p-values and 95% confidence intervals (limma default for `confint = TRUE`).

VSN differences are not directly interchangeable with ordinary RNA log2 fold changes. The export separately records the observed, pre-VSN difference on the DEP log2 scale (`observed_log2FC`) for comparison purposes.

## Imputation sensitivity analysis

Apply Bayesian PCA imputation with `DEP::impute(..., fun = "bpca")` to the normalised matrix, with random seed 123, and refit the same limma model and classification thresholds. Observed entries must remain unchanged after imputation. This quantifies sensitivity to the missing-value handling without using imputed values as the primary statistical evidence. Imputation can affect estimated differences and uncertainty; the sensitivity analysis does not prove a specific missingness mechanism.

## Visualisation and downstream integration

The primary volcano plot uses the observed-only VSN contrast and -log10(BH-adjusted p); dashed lines represent the classification thresholds. The UBTF abundance plot shows observed VSN intensities, group means and standard deviations. Protein-group identifiers and both primary and sensitivity statistics are exported with explicit column names. Module 4B uses the observed-only VSN difference and primary BH-adjusted p-value for integration and protein foreground selection. Protein-group annotations alone do not establish that individual isoforms or paralogous protein products are distinguishable by peptide evidence.

## Reproducibility checks

The script checks sample labels, identifier uniqueness, matrix dimensions, missingness preservation, contrast orientation, finite model outputs, and preservation of observed entries after imputation. When an authorised historical direct-limma sensitivity table is present, it checks the same feature membership, classification identity and absolute numerical agreement within 1e-7. The historical comparison is optional, not part of the primary statistical method. Output directories are protected against accidental overwriting, and runtime `sessionInfo()` is saved.

No numerical findings, differential protein lists, plots or experimental tables are included in this publication copy. The original local scripts and results are retained separately. The source script acknowledges the course MS-basic-post-processing workflow attributed to Dick Zijlmans and Module 4 manual; separate course source materials are not redistributed here.
