# OMICS IN PRACTICE - Module 4B: revised import and input validation
# Adapted from the original 01_import_and_inspect.R.
# RNA: 4d vs 0h; protein: 4d drug vs DMSO (as recorded in original script).
# Run through scripts_revised/run_matching.R from the Module 4B project root.
library(tidyverse)

input_files <- c(
  RNA = "data/DE_4d_vs_0h.tsv",
  protein_revised = "data/Proteomics_final_results_revised.tsv",
  annotation = "data/gene_annotation.tsv",
  protein_original = "data/Proteomics_final_results.tsv",
  matching_original = "results/rna_protein_matched.tsv"
)
output_dir <- "revision_review"
stopifnot(all(file.exists(input_files)))
if (file.exists(output_dir) || dir.exists(output_dir)) {
  stop("revision_review already exists. Preserve it; do not overwrite a review run.")
}

rna_raw <- read_tsv(input_files[["RNA"]], show_col_types = FALSE)
prot_raw <- read_tsv(input_files[["protein_revised"]], show_col_types = FALSE)
annotation_raw <- read_tsv(input_files[["annotation"]], show_col_types = FALSE)
prot_original <- read_tsv(input_files[["protein_original"]], show_col_types = FALSE)

observed_dmso <- paste0("VSN_observed_DMSO_", 1:3)
observed_drug <- paste0("VSN_observed_drug_", 1:3)
required_protein <- c("name", "Genes", "Protein.Group", "ID", "num_NAs",
  "imputed", "observed_log2FC", "VSN_difference_no_imputation",
  "p_no_imputation", "BH_no_imputation", "significance_no_imputation",
  "VSN_difference_with_imputation", "BH_with_imputation",
  "significance_with_imputation", observed_dmso, observed_drug)
stopifnot(
  all(c("gene_id", "log2FoldChange", "log2FC_shrunk", "pvalue", "padj") %in% names(rna_raw)),
  all(c("gene_id", "gene_symbol") %in% names(annotation_raw)),
  all(required_protein %in% names(prot_raw)),
  !anyNA(prot_raw$name), !anyDuplicated(prot_raw$name)
)

# Review-specific check against the actual original integration input.
identity_cols <- c("name", "Genes", "Protein.Group", "ID")
identity_checks <- vapply(identity_cols, function(nm) {
  identical(prot_raw[[nm]], prot_original[[nm]])
}, logical(1))
shared_stats <- c("observed_log2FC", "VSN_difference_no_imputation", "BH_no_imputation")
stopifnot(all(c(identity_cols, shared_stats, "significance_no_imputation") %in% names(prot_original)))
numeric_checks <- vapply(shared_stats, function(nm) {
  isTRUE(all.equal(prot_raw[[nm]], prot_original[[nm]], tolerance = 1e-8))
}, logical(1))
classes_identical <- identical(prot_raw$significance_no_imputation,
                              prot_original$significance_no_imputation)
stopifnot(all(identity_checks), all(numeric_checks), classes_identical)

# Nothing in the original data/, results/ or figures/ directories is modified.
stopifnot(dir.create(output_dir))
stopifnot(dir.create(file.path(output_dir, "results")),
          dir.create(file.path(output_dir, "documentation")))
result <- function(filename) file.path(output_dir, "results", filename)
document <- function(filename) file.path(output_dir, "documentation", filename)

input_summary <- tibble(dataset = c("RNA", "Protein revised", "Annotation", "Protein original"),
  rows = c(nrow(rna_raw), nrow(prot_raw), nrow(annotation_raw), nrow(prot_original)),
  columns = c(ncol(rna_raw), ncol(prot_raw), ncol(annotation_raw), ncol(prot_original)))
print(input_summary)
write_tsv(input_summary, document("input_summary.tsv"))
write_tsv(tibble(dataset = names(input_files), path = unname(input_files),
                 md5 = unname(tools::md5sum(input_files))), document("input_checksums.tsv"))
input_checks <- tibble(check = c(paste0("identical_", names(identity_checks)),
  paste0("agrees_", names(numeric_checks)), "non_imputed_classification_identical"),
  passed = c(unname(identity_checks), unname(numeric_checks), classes_identical))
write_tsv(input_checks, document("protein_input_validation.tsv"))
print(input_checks)
