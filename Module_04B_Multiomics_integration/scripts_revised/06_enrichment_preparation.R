# OMICS IN PRACTICE - Module 4B: revised GO enrichment preparation
# Adapted from the original 06_enrichment_preparation.R.
# Retain assay-specific backgrounds and broader RNA foreground criteria.
# Use primary non-imputed limma results for protein selection.
rna_bg <- rna_one |> filter(is.finite(padj), is.finite(log2FoldChange))
protein_bg <- prot_one |> filter(is.finite(BH_no_imputation), is.finite(VSN_difference_no_imputation))
rna_up <- rna_bg |> filter(padj < alpha, log2FoldChange > 0)
rna_down <- rna_bg |> filter(padj < alpha, log2FoldChange < 0)
protein_up <- protein_bg |> filter(BH_no_imputation < alpha, VSN_difference_no_imputation > protein_vsn_cut)
protein_down <- protein_bg |> filter(BH_no_imputation < alpha, VSN_difference_no_imputation < -protein_vsn_cut)
# Preserve both candidate symbol lists and actual PANTHER identifier types.
# Use ID throughout protein submission and subsequent contributor lookup.
ids <- function(x, col) unique(str_trim(as.character(x[[col]])))
lists <- list(
  RNA_background = ids(rna_bg, "gene_symbol"), RNA_up = ids(rna_up, "gene_symbol"),
  RNA_down = ids(rna_down, "gene_symbol"), Protein_background = ids(protein_bg, "gene_symbol"),
  Protein_up = ids(protein_up, "gene_symbol"), Protein_down = ids(protein_down, "gene_symbol"),
  RNA_background_Ensembl = ids(rna_bg, "stable_id"), RNA_up_Ensembl = ids(rna_up, "stable_id"),
  RNA_down_Ensembl = ids(rna_down, "stable_id"), Protein_background_UniProt = ids(protein_bg, "ID"),
  Protein_up_UniProt = ids(protein_up, "ID"), Protein_down_UniProt = ids(protein_down, "ID"))
stopifnot(all(vapply(lists, function(x) length(x) > 0 && !anyNA(x) && all(nzchar(x)), logical(1))))
for (prefix in c("RNA", "Protein")) {
  suffix <- if (prefix == "RNA") "_Ensembl" else "_UniProt"
  for (s in c("", suffix)) {
    bg <- lists[[paste0(prefix, "_background", s)]]
    up <- lists[[paste0(prefix, "_up", s)]]
    down <- lists[[paste0(prefix, "_down", s)]]
    stopifnot(all(up %in% bg), all(down %in% bg), !length(intersect(up, down)))
  }
}
# Exact list membership comparison with historical submissions, not just sizes.
original_lists <- lapply(names(lists), function(nm) read_lines(file.path("results/enrichment", paste0(nm, ".txt"))))
names(original_lists) <- names(lists)
list_comparison <- map_dfr(names(lists), function(nm) {
  old <- original_lists[[nm]]; new <- lists[[nm]]
  tibble(list = nm, original_n = length(unique(old)), revised_n = length(new),
         removed_n = length(setdiff(old, new)), added_n = length(setdiff(new, old)),
         same_membership = setequal(old, new))
})
list_changes <- map_dfr(names(lists), function(nm) {
  removed <- setdiff(original_lists[[nm]], lists[[nm]])
  added <- setdiff(lists[[nm]], original_lists[[nm]])
  bind_rows(tibble(list = rep(nm,length(removed)), change = rep("removed",length(removed)), identifier = removed),
            tibble(list = rep(nm,length(added)), change = rep("added",length(added)), identifier = added))
})
print(list_comparison, n = Inf, width = Inf)
print(filter(list_changes, str_ends(list, "_UniProt")), n = Inf)
# QC: representative IDs retained exactly as submitted, including isoform suffixes.
protein_lookup <- protein_bg |> transmute(input_id = str_trim(ID), gene_symbol,
  Protein.Group, Protein_VSN_difference = VSN_difference_no_imputation, Protein_BH = BH_no_imputation)
protein_accession_qc <- protein_lookup |> summarise(total_rows = n(),
  missing_IDs = sum(is.na(input_id) | input_id == ""), duplicated_IDs = sum(duplicated(input_id)),
  ID_not_first_accession = sum(input_id != str_trim(str_extract(Protein.Group, "^[^;,]+")), na.rm = TRUE))
print(protein_accession_qc, width = Inf)
# Do not assume PANTHER mapping or enrichment counts from the previous run.
for (nm in names(lists)) write_lines(lists[[nm]], enrichment(paste0(nm, ".txt")))
write_tsv(list_comparison, enrichment("enrichment_list_comparison.tsv"))
write_tsv(list_changes, enrichment("enrichment_list_changes.tsv"))
write_tsv(tibble(list = names(lists)[1:6], n = lengths(lists)[1:6]), enrichment("enrichment_summary.tsv"))
write_tsv(protein_accession_qc, enrichment("protein_accession_QC.tsv"))
write_tsv(protein_lookup, enrichment("protein_lookup.tsv"))
# List comparison is an input-level check; PANTHER effective counts and FDR await new submissions.
