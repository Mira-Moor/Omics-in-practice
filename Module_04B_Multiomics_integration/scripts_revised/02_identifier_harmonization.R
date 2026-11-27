# Module 4B: revised identifier harmonisation
# Original stable Ensembl ID mapping and ambiguity policy retained.
rna_ids <- rna_raw |>
  mutate(stable_id = str_remove(gene_id, "\\.[0-9]+$"))
annotation_ids <- annotation_raw |>
  rename(annotation_gene_id = gene_id) |>
  mutate(stable_id = str_remove(annotation_gene_id, "\\.[0-9]+$"),
         gene_symbol = na_if(str_trim(gene_symbol), ""))
stopifnot(!anyNA(rna_ids$stable_id), !anyNA(annotation_ids$stable_id),
          !anyDuplicated(rna_ids$stable_id), !anyDuplicated(annotation_ids$stable_id))

rna_mapped <- rna_ids |>
  left_join(annotation_ids, by = "stable_id", relationship = "one-to-one")
stopifnot(nrow(rna_mapped) == nrow(rna_raw))

rna_mapping_summary <- rna_mapped |>
  summarise(total_genes = n(), mapped_genes = sum(!is.na(gene_symbol)),
    unmapped_genes = sum(is.na(gene_symbol)),
    mapping_percentage = 100 * mean(!is.na(gene_symbol)),
    exact_version_matches = sum(gene_id == annotation_gene_id, na.rm = TRUE),
    different_versions = sum(gene_id != annotation_gene_id, na.rm = TRUE))
rna_unmapped <- rna_mapped |> filter(is.na(gene_symbol))
rna_duplicate_symbols <- rna_mapped |>
  filter(!is.na(gene_symbol)) |> count(gene_symbol) |> filter(n > 1)
annotation_duplicate_symbols <- annotation_ids |>
  filter(!is.na(gene_symbol)) |> count(gene_symbol) |> filter(n > 1)
rna_annotation_ambiguous <- rna_mapped |>
  filter(gene_symbol %in% annotation_duplicate_symbols$gene_symbol)

print(rna_mapping_summary, width = Inf)
write_tsv(rna_mapping_summary, document("rna_mapping_summary.tsv"))
write_tsv(select(rna_unmapped, gene_id, stable_id), document("rna_unmapped.tsv"))
write_tsv(rna_duplicate_symbols, document("rna_duplicate_symbols.tsv"))
write_tsv(annotation_duplicate_symbols, document("annotation_duplicate_symbols.tsv"))
write_tsv(select(rna_annotation_ambiguous, gene_id, stable_id, gene_symbol),
          document("rna_ambiguous_symbols.tsv"))
