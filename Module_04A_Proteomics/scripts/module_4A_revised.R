# OMICS IN PRACTICE - MODULE 4A: Proteomics (drug vs DMSO; UBTF)
# Revised from module_4.R (26 November 2026), itself adapted from
# Dick Zijlmans's MS-basic-post-processing pipeline and Module 4 manual.
# Primary: non-imputed limma on VSN intensities; BPCA is sensitivity only.
# Run from the Module_4A_proteomics project root in a fresh R session.
# All outputs go into a NEW review folder; original outputs are read only.

library(tidyverse)
library(DEP)
library(SummarizedExperiment)

input_file <- "data/Proper_filtered_DMSO_and_DMSO_drug_omics.txt"
output_dir <- "revision_review"
alpha <- 0.05
vsn_cut <- 1
seed <- 123
stopifnot(file.exists(input_file))
if (dir.exists(output_dir) || file.exists(output_dir)) {
  stop("Review folder already exists. Choose a new output_dir; do not overwrite.")
}
for (subdir in c("results", "figures", "documentation")) {
  dir.create(file.path(output_dir, subdir), recursive = TRUE)
}
result <- function(file) file.path(output_dir, "results", file)
figure <- function(file) file.path(output_dir, "figures", file)
document <- function(file) file.path(output_dir, "documentation", file)
save_plot <- function(plot, stem, width, height, png = FALSE) {
  ggsave(figure(paste0(stem, ".pdf")), plot, width = width, height = height)
  if (png) ggsave(figure(paste0(stem, ".png")), plot,
                  width = width, height = height, dpi = 300, bg = "white")
}
set.seed(seed)

# 1. Data preparation ---------------------------------------------------------
raw <- read_tsv(input_file, show_col_types = FALSE)
raw_cols <- c("int_DMSO_1", "int_DMSO_2", "int_DMSO_3",
              "int_DMSO_drug_1", "int_DMSO_drug_2", "int_DMSO_drug_3")
samples <- c("DMSO_1", "DMSO_2", "DMSO_3", "drug_1", "drug_2", "drug_3")
experimental_design <- data.frame(label = samples,
  condition = rep(c("DMSO", "drug"), each = 3), replicate = rep(1:3, 2))
stopifnot(all(c(raw_cols, "Genes", "Protein.Group") %in% names(raw)),
          all(vapply(raw[raw_cols], is.numeric, logical(1))))
raw_matrix <- as.matrix(raw[raw_cols])
stopifnot(!any(is.infinite(raw_matrix)), !any(raw_matrix < 0, na.rm = TRUE))
write_tsv(experimental_design, document("experimental_design.tsv"))
prepared <- raw
names(prepared)[match(raw_cols, names(prepared))] <- samples
unique_proteins <- DEP::make_unique(prepared, names = "Genes",
                                   ids = "Protein.Group", delim = ";")
stopifnot(!anyDuplicated(unique_proteins$name))
se <- DEP::make_se(proteins_unique = unique_proteins,
                   columns = match(samples, names(unique_proteins)),
                   expdesign = experimental_design)
mat <- assay(se)
stopifnot(identical(colnames(mat), samples), !any(is.infinite(mat)))
# Preserve original filter: at least two observed values in EACH group.
dmso <- samples[1:3]
drug <- samples[4:6]
keep <- rowSums(!is.na(mat[, dmso, drop = FALSE])) >= 2 &
        rowSums(!is.na(mat[, drug, drop = FALSE])) >= 2
filtered <- se[keep, ]
stopifnot(nrow(filtered) > 0)
before_vsn <- assay(filtered)
write_tsv(tibble(sample = samples,
  missing_raw = colSums(is.na(raw_matrix)),
  zero_raw = colSums(raw_matrix == 0, na.rm = TRUE),
  missing_after_filtering = colSums(is.na(before_vsn))),
  document("sample_missingness.tsv"))
saveRDS(filtered, result("proteomics_filtered.rds"))

# 2. VSN normalisation and QC -------------------------------------------------
normalized <- DEP::normalize_vsn(filtered)
observed <- assay(normalized)
stopifnot(identical(dimnames(before_vsn), dimnames(observed)),
          identical(is.na(before_vsn), is.na(observed)),
          !any(is.infinite(observed)))
missing_mask <- is.na(observed)
num_NAs <- rowSums(missing_mask)
saveRDS(normalized, result("proteomics_normalized.rds"))
saveRDS(missing_mask, result("missing_mask.rds"))
save_plot(DEP::plot_normalization(filtered, normalized), "QC_normalization", 10, 6)
pdf(figure("QC_meanSD_before_VSN.pdf"), width = 8, height = 6)
vsn::meanSdPlot(before_vsn)
dev.off()
pdf(figure("QC_meanSD_after_VSN.pdf"), width = 8, height = 6)
vsn::meanSdPlot(observed)
dev.off()
write_tsv(tibble(sample = samples,
  median_before = apply(before_vsn, 2, median, na.rm = TRUE),
  median_after = apply(observed, 2, median, na.rm = TRUE),
  mean_VSN_shift = colMeans(observed - before_vsn, na.rm = TRUE)),
  document("normalization_summary.tsv"))

# 3. Primary differential abundance: observed values only ---------------------
# Same two-group, unpaired model as the original sensitivity analysis.
# Independence / any experimental pairing must be confirmed from metadata.
condition <- factor(colData(normalized)$condition, levels = c("DMSO", "drug"))
stopifnot(identical(as.character(condition), experimental_design$condition))
design <- model.matrix(~ 0 + condition)
colnames(design) <- c("DMSO", "drug")
rownames(design) <- samples
contrast <- limma::makeContrasts(drug_vs_DMSO = drug - DMSO, levels = design)
fit_limma <- function(x) {
  fit <- limma::lmFit(x, design)
  fit <- limma::contrasts.fit(fit, contrast)
  fit <- limma::eBayes(fit)
  tab <- limma::topTable(fit, coef = "drug_vs_DMSO", number = Inf,
                         adjust.method = "BH", sort.by = "none", confint = TRUE)
  stopifnot(setequal(rownames(x), rownames(tab)))
  tab <- tab[rownames(x), , drop = FALSE]
  # The design has two independent groups; validate contrast orientation.
  expected <- rowMeans(x[, drug, drop = FALSE], na.rm = TRUE) -
              rowMeans(x[, dmso, drop = FALSE], na.rm = TRUE)
  stopifnot(all(is.finite(tab$logFC)), all(is.finite(tab$P.Value)),
            all(is.finite(tab$adj.P.Val)),
            isTRUE(all.equal(unname(expected), tab$logFC, tolerance = 1e-8)))
  list(fit = fit, table = tab)
}
classify <- function(effect, adjusted_p) {
  case_when(
    !is.finite(effect) | !is.finite(adjusted_p) ~ NA_character_,
    adjusted_p < alpha & effect > vsn_cut ~ "Increased",
    adjusted_p < alpha & effect < -vsn_cut ~ "Decreased",
    TRUE ~ "Not significant")
}
primary <- fit_limma(observed)

# 4. Sensitivity analysis: BPCA followed by the same limma model ---------------
set.seed(seed)
imputed_se <- DEP::impute(normalized, fun = "bpca")
imputed_matrix <- assay(imputed_se)
stopifnot(identical(dimnames(observed), dimnames(imputed_matrix)),
          all(is.finite(imputed_matrix)),
          isTRUE(all.equal(observed[!missing_mask], imputed_matrix[!missing_mask])))
sensitivity <- fit_limma(imputed_matrix)
saveRDS(imputed_se, result("proteomics_imputed.rds"))
annotations <- as.data.frame(rowData(normalized))
stopifnot(identical(rownames(annotations), rownames(observed)),
          all(c("name", "Genes", "Protein.Group", "ID") %in% names(annotations)),
          identical(as.character(annotations$name), rownames(observed)))
# Use explicit labels for primary and sensitivity results; no ambiguous aliases.
final <- annotations[, c("name", "Genes", "Protein.Group", "ID"), drop = FALSE]
if ("First.Protein.Description" %in% names(annotations)) {
  final$First.Protein.Description <- annotations$First.Protein.Description
}
final <- final |>
  mutate(num_NAs = unname(num_NAs), imputed = num_NAs > 0,
    observed_log2FC = unname(rowMeans(before_vsn[, drug, drop = FALSE], na.rm = TRUE) -
                            rowMeans(before_vsn[, dmso, drop = FALSE], na.rm = TRUE)),
    VSN_difference_no_imputation = primary$table$logFC,
    p_no_imputation = primary$table$P.Value,
    BH_no_imputation = primary$table$adj.P.Val,
    CI_lower_no_imputation = primary$table$CI.L,
    CI_upper_no_imputation = primary$table$CI.R,
    significance_no_imputation = classify(VSN_difference_no_imputation, BH_no_imputation),
    VSN_difference_with_imputation = sensitivity$table$logFC,
    p_with_imputation = sensitivity$table$P.Value,
    BH_with_imputation = sensitivity$table$adj.P.Val,
    CI_lower_with_imputation = sensitivity$table$CI.L,
    CI_upper_with_imputation = sensitivity$table$CI.R,
    significance_with_imputation = classify(VSN_difference_with_imputation, BH_with_imputation),
    classification_stable = significance_no_imputation == significance_with_imputation)
# Preserve both sets of intensities, clearly labelled (NA retained for observed).
observed_export <- as.data.frame(observed)
names(observed_export) <- paste0("VSN_observed_", samples)
imputed_export <- as.data.frame(imputed_matrix)
names(imputed_export) <- paste0("VSN_imputed_", samples)
final <- bind_cols(final, observed_export, imputed_export)
comparison <- final |>
  transmute(name, Genes, Protein.Group, imputed,
    FC_with_imputation = VSN_difference_with_imputation,
    FC_without_imputation = VSN_difference_no_imputation,
    p_with_imputation, p_without_imputation = p_no_imputation,
    BH_with_imputation, BH_without_imputation = BH_no_imputation,
    class_with_imputation = significance_with_imputation,
    class_without_imputation = significance_no_imputation)

# 5. Visualisation ------------------------------------------------------------
condition_colors <- c(DMSO = "#507FA9", drug = "#C07850")
make_pca <- function(x, title, stem) {
  pca <- prcomp(t(x), center = TRUE, scale. = FALSE)
  variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  scores <- as.data.frame(pca$x) |>
    rownames_to_column("sample") |>
    mutate(condition = experimental_design$condition[match(sample, samples)])
  plot <- ggplot(scores, aes(PC1, PC2, colour = condition)) +
    geom_point(size = 4) +
    ggrepel::geom_text_repel(aes(label = sample), seed = seed, show.legend = FALSE) +
    scale_colour_manual(values = condition_colors) +
    labs(title = title, subtitle = paste(nrow(x), "protein groups"),
         x = sprintf("PC1 (%.2f%%)", variance[1]),
         y = sprintf("PC2 (%.2f%%)", variance[2]), colour = "Condition") +
    theme_classic(base_size = 12)
  save_plot(plot, stem, 6, 5, png = TRUE)
  write_tsv(scores, result(paste0(stem, "_scores.tsv")))
  saveRDS(pca, result(paste0(stem, ".rds")))
  variance
}
complete <- num_NAs == 0
stopifnot(sum(complete) >= 2)
pca_complete <- make_pca(observed[complete, , drop = FALSE],
                        "Proteomics PCA - complete cases", "PCA_proteomics")
pca_imputed <- make_pca(imputed_matrix, "Proteomics PCA - BPCA sensitivity",
                       "QC_PCA_imputed")
write_tsv(tibble(component = seq_along(pca_complete),
  complete_cases = pca_complete, with_imputation = pca_imputed),
  result("PCA_variance_comparison.tsv"))
if (any(missing_mask)) {
  imputation_qc <- tibble(intensity = c(observed[!missing_mask], imputed_matrix[missing_mask]),
    type = rep(c("Observed", "Imputed"), c(sum(!missing_mask), sum(missing_mask))))
  imputation_plot <- ggplot(imputation_qc, aes(intensity, fill = type, colour = type)) +
    geom_density(alpha = 0.3) + theme_classic() +
    labs(x = "VSN-normalised protein intensity", y = "Density", title = "Imputation QC")
  save_plot(imputation_plot, "QC_imputation", 8, 5)
}
ubtf <- dplyr::filter(final, Genes == "UBTF")
stopifnot(nrow(ubtf) == 1)
volcano_data <- final |>
  mutate(neg_log10_BH = -log10(pmax(BH_no_imputation, .Machine$double.xmin)))
volcano <- ggplot(volcano_data, aes(VSN_difference_no_imputation, neg_log10_BH)) +
  geom_point(aes(colour = significance_no_imputation), size = 1.5, alpha = 0.65) +
  geom_vline(xintercept = c(-vsn_cut, vsn_cut), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = c(Decreased = "#507FA9", Increased = "#C07850",
                                 "Not significant" = "grey75")) +
  geom_point(data = dplyr::filter(volcano_data, Genes == "UBTF"), shape = 21,
             fill = "#E5C453", colour = "black", size = 3.5) +
  ggrepel::geom_text_repel(data = dplyr::filter(volcano_data, Genes == "UBTF"),
                          aes(label = Genes), seed = seed, colour = "black") +
  labs(title = "Proteomics: Drug vs DMSO", subtitle = "Limma without imputation",
       x = "VSN-normalised abundance difference", y = expression(-log[10](BH)),
       colour = "Differential abundance") + theme_classic(base_size = 12)
save_plot(volcano, "Volcano_proteomics", 8, 6, png = TRUE)
ubtf_abundance <- experimental_design |>
  mutate(abundance = as.numeric(observed[ubtf$name, samples])) |>
  dplyr::rename(sample = label)
ubtf_summary <- ubtf_abundance |>
  group_by(condition) |>
  summarise(n = sum(!is.na(abundance)), mean_abundance = mean(abundance, na.rm = TRUE),
            sd_abundance = sd(abundance, na.rm = TRUE), .groups = "drop")
ubtf_plot <- ggplot(ubtf_abundance, aes(condition, abundance, colour = condition)) +
  geom_errorbar(data = ubtf_summary,
    aes(ymin = mean_abundance - sd_abundance, ymax = mean_abundance + sd_abundance,
        x = condition, colour = condition), inherit.aes = FALSE, width = 0.15) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.4) +
  geom_point(size = 3.5, position = position_jitter(width = 0.08, height = 0, seed = seed)) +
  scale_colour_manual(values = condition_colors) +
  labs(title = "UBTF protein abundance", subtitle = sprintf("BH-adjusted p = %.4f", ubtf$BH_no_imputation),
       x = NULL, y = "VSN-normalised protein intensity") +
  theme_classic(base_size = 12) + theme(legend.position = "none")
save_plot(ubtf_plot, "UBTF_protein_abundance", 5, 5, png = TRUE)

# 6. Export and verification ---------------------------------------------------
write_tsv(final, result("Proteomics_final_results.tsv"))
saveRDS(final, result("Proteomics_final_results.rds"))
saveRDS(primary$fit, result("limma_primary_fit.rds"))
saveRDS(sensitivity$fit, result("limma_BPCA_sensitivity_fit.rds"))
write_tsv(comparison, result("Differential_abundance_sensitivity.tsv"))
write_tsv(dplyr::filter(comparison, class_with_imputation != class_without_imputation),
          result("Differential_abundance_classification_changes.tsv"))
for (direction in c("Increased", "Decreased")) {
  selected <- dplyr::filter(final, significance_no_imputation == direction)
  write_tsv(selected, result(paste0("Proteomics_", tolower(direction), "_BH.tsv")))
  top <- selected[order(abs(selected$VSN_difference_no_imputation), decreasing = TRUE), ]
  write_tsv(head(top, 10), result(paste0("top_10_", tolower(direction), "_proteins.tsv")))
}
write_tsv(ubtf, result("UBTF_differential_abundance.tsv"))
write_tsv(ubtf_abundance, result("UBTF_abundance.tsv"))
write_tsv(ubtf_summary, result("UBTF_summary.tsv"))
counts <- final |> dplyr::count(significance_no_imputation, name = "n")
write_tsv(counts, result("primary_classification_counts.tsv"))
write_tsv(tibble(input_protein_groups = nrow(se), retained = nrow(final),
  complete_cases = sum(complete), imputation_affected = sum(!complete),
  missing_measurements = sum(missing_mask),
  classification_changes = sum(!final$classification_stable)),
  document("analysis_summary.tsv"))
writeLines(capture.output(sessionInfo()), document("sessionInfo_final.txt"))
print(counts)
print(table(comparison$class_with_imputation, comparison$class_without_imputation))
print(ubtf[, c("Genes", "VSN_difference_no_imputation", "BH_no_imputation")])

# Compare against the original direct-limma sensitivity results, when available.
# This is a review gate, not a hardcoded requirement for future new datasets.
reference <- "results/Differential_abundance_sensitivity.tsv"
if (file.exists(reference)) {
  old <- read_tsv(reference, show_col_types = FALSE)
  stopifnot(!anyDuplicated(old$name), setequal(old$name, comparison$name))
  old <- old[match(comparison$name, old$name), ]
  numeric_cols <- c("FC_with_imputation", "FC_without_imputation",
                    "p_with_imputation", "p_without_imputation",
                    "BH_with_imputation", "BH_without_imputation")
  checks <- tibble(metric = numeric_cols,
    max_absolute_difference = vapply(numeric_cols, function(nm) {
      max(abs(old[[nm]] - comparison[[nm]]))
    }, numeric(1))) |>
    mutate(within_tolerance = is.finite(max_absolute_difference) & max_absolute_difference <= 1e-7)
  same_classes <- identical(old$class_with_imputation, comparison$class_with_imputation) &&
                  identical(old$class_without_imputation, comparison$class_without_imputation)
  write_tsv(checks, document("comparison_with_original.tsv"))
  write_tsv(tibble(classifications_identical = same_classes,
    all_numeric_checks_pass = all(checks$within_tolerance)), document("verification_status.tsv"))
  print(checks, n = Inf)
  cat("Original classifications identical:", same_classes, "\n")
  if (!all(checks$within_tolerance) || !same_classes) {
    warning("Original results did not match within tolerance. Review before using new exports.")
  }
} else {
  message("Original sensitivity table absent; equivalence check not performed.")
}
message("Review outputs saved in: ", output_dir)
