# Module 4B: revised RNA-protein matching
# Original conservative one-to-one gene-symbol matching retained.
# Primary effects: original DESeq2 log2FC and non-imputed VSN difference.
rna_one <- rna_mapped |>
  filter(!is.na(gene_symbol), !(gene_symbol %in% annotation_duplicate_symbols$gene_symbol))
stopifnot(!anyDuplicated(rna_one$gene_symbol))
matched <- inner_join(rna_one, prot_one, by = "gene_symbol", relationship = "one-to-one") |>
  filter(is.finite(log2FoldChange), is.finite(VSN_difference_no_imputation))
stopifnot(!anyDuplicated(matched$gene_symbol), nrow(matched) > 0)

matching_summary <- tibble(RNA_original = nrow(rna_raw), RNA_eligible = nrow(rna_one),
  Protein_original = nrow(prot_raw), Protein_eligible = nrow(prot_one),
  Matched_genes = nrow(matched),
  RNA_matching_percentage = 100 * nrow(matched) / nrow(rna_one),
  Protein_matching_percentage = 100 * nrow(matched) / nrow(prot_one))
print(matching_summary, width = Inf)

# Confirm exact membership and identifier correspondence with the original match.
old_matched <- read_tsv(input_files[["matching_original"]], show_col_types = FALSE)
stopifnot(!anyNA(old_matched$gene_symbol), !anyDuplicated(old_matched$gene_symbol))
same_membership <- setequal(matched$gene_symbol, old_matched$gene_symbol)
stopifnot(same_membership)
old_aligned <- old_matched[match(matched$gene_symbol, old_matched$gene_symbol), ]
key_cols <- c("gene_symbol", "gene_id", "name", "ID", "Protein.Group")
stopifnot(all(key_cols %in% names(matched)), all(key_cols %in% names(old_aligned)))
keys_agree <- all(vapply(key_cols, function(nm) identical(matched[[nm]], old_aligned[[nm]]), logical(1)))
comparison_cols <- c("log2FoldChange", "log2FC_shrunk", "observed_log2FC", "VSN_difference_no_imputation", "BH_no_imputation")
stopifnot(all(comparison_cols %in% names(matched)), all(comparison_cols %in% names(old_aligned)))
effects_agree <- all(vapply(comparison_cols, function(nm) {
  isTRUE(all.equal(matched[[nm]], old_aligned[[nm]], tolerance = 1e-8))
}, logical(1)))
complete_effects <- all(vapply(matched[, comparison_cols[1:4]], function(x) all(is.finite(x)), logical(1)))
stopifnot(keys_agree, effects_agree, complete_effects)
validation <- tibble(original_matched = nrow(old_matched), revised_matched = nrow(matched),
  same_gene_membership = same_membership, same_gene_order = identical(matched$gene_symbol, old_matched$gene_symbol),
  identifiers_identical = keys_agree, original_effects_reproduced = effects_agree,
  four_effects_complete = complete_effects)
print(validation, width = Inf)

ubtf <- matched |> filter(gene_symbol == "UBTF") |>
  select(gene_symbol, gene_id, Protein.Group, log2FoldChange, log2FC_shrunk,
         observed_log2FC, VSN_difference_no_imputation, padj, BH_no_imputation, num_NAs)
stopifnot(nrow(ubtf) == 1)
print(ubtf, width = Inf)
write_tsv(matched, result("rna_protein_matched.tsv"))
write_tsv(matching_summary, result("matching_summary.tsv"))
write_tsv(validation, document("matching_validation.tsv"))
write_tsv(ubtf, result("UBTF_matched.tsv"))
# Preserve intermediate objects needed by the next correlation/enrichment stage.
saveRDS(list(matched = matched, rna_one = rna_one, prot_one = prot_one,
             annotation_ids = annotation_ids), result("matching_state.rds"))
writeLines(capture.output(sessionInfo()), document("sessionInfo_matching.txt"))
cat("Module 4B matching review completed. Outputs:", output_dir, "\n")
