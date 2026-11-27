# Run independently from Module_4B_integration project root.
# Requires successful revised matching stage. Does not rerun it.
library(tidyverse)
output_dir <- "revision_review"
result <- function(filename) file.path(output_dir, "results", filename)
document <- function(filename) file.path(output_dir, "documentation", filename)
figure <- function(filename) file.path(output_dir, "figures", filename)
enrichment <- function(filename) file.path(output_dir, "results", "enrichment", filename)
script_files <- file.path("scripts_revised", c("05_correlation_analysis.R", "06_enrichment_preparation.R"))
list_names <- c("RNA_background", "RNA_up", "RNA_down", "Protein_background", "Protein_up", "Protein_down",
                "RNA_background_Ensembl", "RNA_up_Ensembl", "RNA_down_Ensembl",
                "Protein_background_UniProt", "Protein_up_UniProt", "Protein_down_UniProt")
stopifnot(all(file.exists(c(script_files, result("matching_state.rds"), document("matching_validation.tsv"),
  "results/rna_protein_matched_classified.tsv", file.path("results/enrichment", paste0(list_names, ".txt"))))))
validation <- read_tsv(document("matching_validation.tsv"), show_col_types = FALSE)
stopifnot(nrow(validation) == 1, all(unlist(validation[, c("same_gene_membership", "same_gene_order",
  "identifiers_identical", "original_effects_reproduced", "four_effects_complete")])))
state <- readRDS(result("matching_state.rds"))
stopifnot(all(c("matched", "rna_one", "prot_one", "annotation_ids") %in% names(state)))
matched <- state$matched; rna_one <- state$rna_one; prot_one <- state$prot_one
annotation_ids <- state$annotation_ids
outputs <- c(result(c("effect_size_spearman_matrix.tsv", "effect_size_pearson_matrix.tsv",
  "protein_direction_changes.tsv", "differential_category_changes.tsv", "differential_category_comparison.tsv",
  "correlation_summary.tsv", "correlation_sensitivity.tsv", "category_counts.tsv",
  "rna_protein_matched_classified.tsv", "UBTF_classified.tsv")),
  figure(c("RNA_protein_correlation.png", "RNA_protein_correlation.pdf")),
  enrichment(c(paste0(list_names, ".txt"), "enrichment_list_comparison.tsv", "enrichment_list_changes.tsv",
               "enrichment_summary.tsv", "protein_accession_QC.tsv", "protein_lookup.tsv")),
  document("sessionInfo_correlation_enrichment.txt"))
if (any(file.exists(outputs))) stop("Stage 2 outputs already exist. Preserve them; do not overwrite.")
for (folder in c(dirname(figure("x")), dirname(enrichment("x")))) {
  if (!dir.exists(folder)) stopifnot(dir.create(folder, recursive = TRUE))
}
for (script_file in script_files) {
  message("Running: ", script_file)
  source(script_file, local = TRUE)
}
writeLines(capture.output(sessionInfo()), document("sessionInfo_correlation_enrichment.txt"))
stopifnot(all(file.exists(outputs)))
cat("Module 4B correlation and enrichment preparation completed. No PANTHER analysis submitted.\n")
