# OMICS IN PRACTICE - Module 4B: revised correlation and classification
# Adapted from the original 05_correlation_analysis.R.
# Run via run_correlation_enrichment.R; no DESeq2 or limma model refitting.
alpha <- 0.05
rna_lfc_cut <- 1
protein_vsn_cut <- 1
effect_columns <- c("log2FoldChange", "log2FC_shrunk", "observed_log2FC",
                    "VSN_difference_no_imputation")
stopifnot(all(vapply(matched[, effect_columns], function(x) all(is.finite(x)), logical(1))))
spearman_result <- cor.test(matched$log2FoldChange, matched$VSN_difference_no_imputation,
                            method = "spearman", exact = FALSE)
pearson_result <- cor.test(matched$log2FoldChange, matched$VSN_difference_no_imputation,
                           method = "pearson")
correlation_summary <- tibble(method = c("Spearman", "Pearson"),
  coefficient = c(unname(spearman_result$estimate), unname(pearson_result$estimate)),
  p_value = c(spearman_result$p.value, pearson_result$p.value), n_genes = nrow(matched))
print(correlation_summary)
# A numerical p-value of zero is underflow, not a literal zero probability.

# Preserve the four agreed effect-size sensitivity comparisons on identical genes.
correlation_sensitivity <- expand_grid(
  RNA_effect = effect_columns[1:2], Protein_effect = effect_columns[3:4]) |>
  rowwise() |>
  mutate(Spearman = cor(matched[[RNA_effect]], matched[[Protein_effect]], method = "spearman"),
         Pearson = cor(matched[[RNA_effect]], matched[[Protein_effect]], method = "pearson"),
         n_genes = nrow(matched)) |>
  ungroup()
print(correlation_sensitivity, width = Inf)
for (method in c("spearman", "pearson")) {
  matrix_out <- cor(matched[, effect_columns], method = method) |>
    as.data.frame() |> rownames_to_column("effect")
  write_tsv(matrix_out, result(paste0("effect_size_", method, "_matrix.tsv")))
}
protein_direction_changes <- matched |>
  filter(sign(observed_log2FC) != sign(VSN_difference_no_imputation)) |>
  select(gene_symbol, observed_log2FC, VSN_difference_no_imputation)
write_tsv(protein_direction_changes, result("protein_direction_changes.tsv"))

# Classification uses the same primary effects as the scatterplot.
# Missing adjusted p-values do not meet the differential criteria.
matched_classified <- matched |>
  mutate(rna_sig = is.finite(padj) & padj < alpha & abs(log2FoldChange) >= rna_lfc_cut,
         protein_sig = is.finite(BH_no_imputation) & BH_no_imputation < alpha &
           abs(VSN_difference_no_imputation) > protein_vsn_cut,
         same_direction = sign(log2FoldChange) == sign(VSN_difference_no_imputation),
         category = case_when(
           rna_sig & protein_sig & same_direction ~ "Both, same direction",
           rna_sig & protein_sig & !same_direction ~ "Both, opposite direction",
           rna_sig & !protein_sig ~ "RNA only",
           !rna_sig & protein_sig ~ "Protein only", TRUE ~ "Neither"))
category_counts <- matched_classified |> count(category) |> mutate(percentage = 100*n/sum(n))
print(category_counts)
old_classified <- read_tsv("results/rna_protein_matched_classified.tsv", show_col_types = FALSE)
stopifnot(!anyDuplicated(old_classified$gene_symbol),
          setequal(old_classified$gene_symbol, matched_classified$gene_symbol))
comparison <- matched_classified |> select(gene_symbol, category_revised = category) |>
  inner_join(select(old_classified, gene_symbol, category_original = category),
             by = "gene_symbol", relationship = "one-to-one")
changed <- comparison |> filter(category_original != category_revised)
print(changed)
print(table(comparison$category_original, comparison$category_revised))
write_tsv(changed, result("differential_category_changes.tsv"))
write_tsv(comparison |> count(category_original, category_revised),
          result("differential_category_comparison.tsv"))

ubtf <- matched_classified |> filter(gene_symbol == "UBTF")
stopifnot(nrow(ubtf) == 1)
correlation_plot <- ggplot(matched_classified,
  aes(x = log2FoldChange, y = VSN_difference_no_imputation)) +
  geom_hline(yintercept = 0, colour = "grey65", linetype = "dashed") +
  geom_vline(xintercept = 0, colour = "grey65", linetype = "dashed") +
  geom_point(data = filter(matched_classified, category == "Neither"),
             aes(colour = category), alpha = 0.3, size = 1.2) +
  geom_point(data = filter(matched_classified, category != "Neither"),
             aes(colour = category), alpha = 0.8, size = 1.6) +
  scale_colour_manual(values = c("Both, same direction" = "#008B8B",
    "Both, opposite direction" = "#CC79A7", "RNA only" = "#0072B2",
    "Protein only" = "#D55E00", "Neither" = "#999999")) +
  geom_point(data = ubtf, shape = 21, fill = "white", colour = "black", size = 3, stroke = 1) +
  geom_label(data = ubtf, aes(label = gene_symbol), nudge_y = 0.35,
             size = 3.5, colour = "black", fill = "white") +
  labs(title = "RNA-protein abundance-change correlation",
       subtitle = sprintf("Spearman rho = %.3f | Pearson r = %.3f | n = %s",
          spearman_result$estimate, pearson_result$estimate, nrow(matched_classified)),
       x = "RNA log2 fold change (4d vs 0h)",
       y = "Protein VSN-normalised abundance difference\n(4d drug vs DMSO; no imputation)",
       colour = "Differential classification") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom",
        legend.title = element_text(face = "bold")) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))
for (ext in c("png", "pdf")) {
  ggsave(figure(paste0("RNA_protein_correlation.", ext)), correlation_plot,
         width = 8, height = 6.5, units = "in", dpi = 300, bg = "white")
}
write_tsv(correlation_summary, result("correlation_summary.tsv"))
write_tsv(correlation_sensitivity, result("correlation_sensitivity.tsv"))
write_tsv(category_counts, result("category_counts.tsv"))
write_tsv(matched_classified, result("rna_protein_matched_classified.tsv"))
write_tsv(select(ubtf, gene_symbol, log2FoldChange, log2FC_shrunk,
  observed_log2FC, VSN_difference_no_imputation, padj, BH_no_imputation,
  rna_sig, protein_sig, category), result("UBTF_classified.tsv"))
