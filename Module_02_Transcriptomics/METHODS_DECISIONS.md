# Module 2 — Methods decisions

## Alignment and quantification

The original BRB-seq workflow used STARsolo 2.7.9a with a course-provided GRCh38 index. The preserved command specifies forward strand, 14-base barcode at position 1 and 14-base UMI at position 15, barcode whitelist, no cell filtering, unique alignments (`--outFilterMultimapNmax 1`), `Gene` features, and both `NoDedup` and `1MM_Directional` outputs. The downstream counts use only the `1MM_Directional` UMI-deduplicated matrix. The wrapper retains the original read order, R2 followed by R1, as well as the original thread, alignment, BAM and SAM-attribute options.

The count converter preserves the original feature identifiers and barcode column names and verifies matrix dimensions. It creates a dense TSV from the sparse matrix. The precise upstream whitelist/sample metadata construction and STAR-index annotation release have not been independently reconstructed; use the authorised course references and record their provenance where available.

## Differential expression and exploratory quality control

The original DESeq2 scripts use the eight time points as a categorical factor, with 0h as reference. Counts must be nonnegative integers; sample names must be unique and matched between counts and metadata. Genes are retained if at least three samples have counts of at least ten. The model design is `~ condition`. Replicate is stored as a factor but is not included in the fitted design. This assumes independent samples conditional on time point; paired samples, batch effects or repeated measures are not explicitly modelled. Verify experimental design with the course information if those factors are relevant.

The main script estimates size factors and uses the variance-stabilising transformation with `blind = TRUE` for exploratory PCA, sample distances and heatmaps. DESeq2's `plotPCA()` uses its default variable-feature selection. The sample distance heatmap uses Euclidean distances on the transformed matrix. Selected-gene heatmaps include row z-scores and unscaled VST values; the UBTF/variable-gene heatmap includes UBTF and the 19 other most variable genes. The normalised-count UBTF plot shows individual observations on a log scale; it is descriptive, not a significance test for every time point.

## Contrast choice

6h versus 0h represents the early transcriptional response; 4d versus 0h represents the later response and was selected for comparison with the four-day proteomics analysis. The PCA and UBTF trajectory use all eight time points. No additional pairwise genome-wide contrasts are planned. The decision to focus on two contrasts combines the course integration requirement and review of the time-course figures; it is not a claim of prospective selection or proof that other time points lack changes.

Both scripts fit DESeq2 using `DESeq(dds)` and extract the respective contrast with `results(..., alpha = 0.05)`. The original scripts also call `lfcShrink(..., type = "apeglm")` separately using the corresponding coefficient. The 6h export is the `lfcShrink()` result, including its adjusted p-values and shrunken effect. The 4d export is the `results()` table with a separate column of shrunken effects. Although both explicitly requested 0.05 for the initial `results()` call, the independent filtering settings of the separately generated shrinkage result have not been verified to be identical. No retrospective change to the original exports is made. Do not claim identical filtering behaviour without checking the fitted objects and historical package versions.

## Final volcano plots

Both plots use shrunken log2 fold changes, and classify genes using adjusted p < 0.05 and absolute shrunken log2 fold change >= 1. Adjusted p-values are from the respective original exports; this is a combined reporting threshold, not a formal test against a minimum absolute effect size. Genes that do not meet both thresholds can still have adjusted p-values below 0.05. Missing/nonfinite effects or adjusted p-values are omitted from plotting and counted. Adjusted p-values below `.Machine$double.xmin` are floored only for the plotted coordinate; stored p-values and classifications remain unchanged. Identical axis limits are derived from both plots.

Ensembl identifiers remain the primary keys. For display, the existing annotation is reduced to unambiguous exact mappings; if unavailable, the stable identifier without its version suffix is used only when it maps unambiguously to a symbol. Unmapped genes remain in the plot. The three most significant mapped genes per direction (ordered by adjusted p-value, absolute effect, then identifier) are labelled, excluding UBTF, which is independently highlighted. Duplicate label strings receive their identifiers. The 6h categories are compared to the original export. The plotted thresholds do not define the 4d Module 4B categories.

## Link to Module 4B

The integration uses the original unshrunken 4d RNA effect estimates and the original adjusted p-values from `results()`. Shrunken estimates are retained for visualisation and sensitivity analysis. The Module 4B RNA enrichment foreground uses its separately documented adjusted-p-value/direction rule. Do not substitute the manuscript volcano classification for the integration or enrichment rules. The RNA comparison uses baseline (0h), whereas the proteomics comparison uses the 4-day DMSO control; these are not identical experimental contrasts.

## Interpretation and limitations

The time-course design characterises treatment-associated expression changes. Early and late responses cannot by themselves distinguish direct from indirect drug effects, and expression changes alone do not prove cellular differentiation. The analysis is exploratory and the existing model does not explicitly adjust for batch or pairing. All original results remain local. The publication wrapper changes paths only; historical software versions and reference construction should be recorded where available. The final plots were run and reviewed on the original exports, but the complete publication workflow has not been rerun from a clean clone.
