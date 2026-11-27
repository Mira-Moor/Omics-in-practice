# Module 4B: revised proteomics preparation
# Validate the primary non-imputed contrast; retain original identifier exclusions.
observed <- as.matrix(prot_raw[, c(observed_dmso, observed_drug)])
stopifnot(is.numeric(observed), all(is.na(observed) | is.finite(observed)),
          all(rowSums(is.finite(observed[, observed_dmso, drop = FALSE])) >= 2),
          all(rowSums(is.finite(observed[, observed_drug, drop = FALSE])) >= 2),
          all(rowSums(is.na(observed)) == prot_raw$num_NAs))

prot_checked <- prot_raw |>
  mutate(mean_DMSO_observed = rowMeans(observed[, observed_dmso, drop = FALSE], na.rm = TRUE),
         mean_drug_observed = rowMeans(observed[, observed_drug, drop = FALSE], na.rm = TRUE),
         calculated_difference = mean_drug_observed - mean_DMSO_observed,
         difference_error = calculated_difference - VSN_difference_no_imputation)
max_difference_error <- max(abs(prot_checked$difference_error))
stopifnot(is.finite(max_difference_error), max_difference_error < 0.01)
cat("Maximum non-imputed contrast error:", max_difference_error, "\n")

# Original protein-symbol filtering: exclude blank or multi-gene annotations,
# then exclude every protein group associated with a duplicated gene symbol.
prot_annotated <- prot_checked |>
  mutate(gene_symbol = na_if(str_trim(Genes), ""),
         is_blank_gene = is.na(gene_symbol),
         is_ambiguous = str_detect(gene_symbol, "[;,]"))
prot_ambiguous <- prot_annotated |> filter(is_ambiguous | is_blank_gene)
prot_single <- prot_annotated |> filter(!is_blank_gene, !is_ambiguous)
prot_counted <- prot_single |> add_count(gene_symbol, name = "protein_rows_per_gene")
prot_duplicate_symbols <- prot_single |> count(gene_symbol) |> filter(n > 1)
prot_duplicates <- prot_counted |> filter(protein_rows_per_gene > 1)
prot_one <- prot_counted |> filter(protein_rows_per_gene == 1)
stopifnot(!anyNA(prot_one$gene_symbol), !anyDuplicated(prot_one$gene_symbol),
          nrow(prot_ambiguous) + nrow(prot_duplicates) + nrow(prot_one) == nrow(prot_raw))

protein_mapping_summary <- tibble(input_groups = nrow(prot_raw),
  missing_symbols = sum(prot_annotated$is_blank_gene),
  multiple_symbols = sum(prot_annotated$is_ambiguous, na.rm = TRUE),
  duplicated_symbol_groups = nrow(prot_duplicates), eligible_groups = nrow(prot_one),
  max_non_imputed_contrast_error = max_difference_error)
print(protein_mapping_summary, width = Inf)
write_tsv(protein_mapping_summary, document("protein_mapping_summary.tsv"))
write_tsv(select(prot_ambiguous, name, Genes, Protein.Group, ID),
          document("protein_excluded_ambiguous.tsv"))
write_tsv(select(prot_duplicates, name, gene_symbol, Protein.Group, ID),
          document("protein_excluded_duplicates.tsv"))
