# OMICS IN PRACTICE - Module 4B: revised GO enrichment analysis
# Adapted from the original 07_enrichment_analysis.R (46 numbered steps).
# Run from the Module_4B_integration project root, after revised scripts 01-06.
# Retain original RNA exports; use new protein PANTHER exports (GO BP complete,
# Fisher exact, FDR; GO release 2026-04-28). No web submissions are made here.
# Version 3: validate printed precision and record table-only GO root.
# All outputs go to revision_review/enrichment_validation_v3; preserve v1 and v2.
# configured mapping-pair exception is empirically supported, not a verified historical mapping.
library(tidyverse)

alpha <- 0.05
protein_vsn_cut <- 1
old_dir <- "results/enrichment"
input_dir <- "revision_review"
output_dir <- file.path(input_dir, "enrichment_validation_v3")
input_enrichment <- function(x) file.path(input_dir, "results", "enrichment", x)
enrichment <- function(x) file.path(output_dir, "results", "enrichment", x)
figure <- function(x) file.path(output_dir, "figures", x)
document <- function(x) file.path(output_dir, "documentation", x)
analyses <- c("RNA_up", "RNA_down", "Protein_up", "Protein_down")
# Authorised local configuration: selected terms and audit values are not public.
config_path <- "config/private_enrichment.R"
if (!file.exists(config_path)) stop("Missing private enrichment configuration; see README.md")
private <- dget(config_path)
stopifnot(is.list(private), length(private$target_go_ids) > 0L,
          all(grepl("^GO:[0-9]{7}$", private$target_go_ids)),
          !anyDuplicated(private$target_go_ids),
          length(private$mapping_pair_ids) == 2L,
          all(grepl("^ENSG[0-9]+$", private$mapping_pair_ids)),
          !anyDuplicated(private$mapping_pair_ids),
          length(private$expected_adjustments) == 1L,
          is.finite(private$expected_adjustments), private$expected_adjustments >= 0L,
          length(private$submitted_foreground) == 4L,
          length(private$submitted_background) == 4L,
          length(private$mapped_foreground) == 4L,
          length(private$mapped_background) == 4L,
          length(private$attribution_symbols) == 2L)
target_go_ids <- private$target_go_ids

# 1. Input provenance and preflight checks
# The RNA lists and backgrounds were verified unchanged by revised script 06.
table_paths <- c(
  RNA_up = file.path(old_dir, "RNA_up_GO_Ensembl_all_results.txt"),
  RNA_down = file.path(old_dir, "RNA_down_GO_BP_Ensembl_all_results.txt"),
  Protein_up = input_enrichment("Protein_up_GO_BP_UniProt_all_results.txt"),
  Protein_down = input_enrichment("Protein_down_GO_BP_UniProt_all_results.txt"))
json_paths <- c(
  RNA_up = file.path(old_dir, "RNA_up_GO_BP_Ensembl_verified.json"),
  RNA_down = file.path(old_dir, "RNA_down_GO_BP_Ensembl_verified.json"),
  Protein_up = input_enrichment("Protein_up_GO_BP_UniProt_verified.json"),
  Protein_down = input_enrichment("Protein_down_GO_BP_UniProt_verified.json"))
foreground_names <- setNames(c("RNA_up_Ensembl.txt", "RNA_down_Ensembl.txt",
                               "Protein_up_UniProt.txt", "Protein_down_UniProt.txt"), analyses)
background_names <- setNames(c(rep("RNA_background_Ensembl.txt", 2),
                               rep("Protein_background_UniProt.txt", 2)), analyses)
old_significant_path <- file.path(old_dir, "GO_significant_overrepresented.tsv")
old_shared_path <- file.path(old_dir, "GO_shared_up_terms.tsv")
old_genes_path <- file.path(old_dir, "GO_shared_contributing_genes.tsv")
state_path <- file.path(input_dir, "results", "matching_state.rds")
required <- c(table_paths, json_paths, input_enrichment(foreground_names),
              input_enrichment(background_names), file.path(old_dir, foreground_names[1:2]),
              file.path(old_dir, background_names[1:2]), input_enrichment("protein_lookup.tsv"),
              old_significant_path, old_shared_path, old_genes_path, state_path)
if (!all(file.exists(required))) stop("Missing required files:\n", paste(required[!file.exists(required)], collapse = "\n"))
stopifnot(all(file.info(required)$size > 0), requireNamespace("jsonlite", quietly = TRUE))
outputs <- c(enrichment(c("GO_all_combined.tsv", "GO_significant_overrepresented.tsv", "GO_results_summary.tsv",
  "GO_significant_term_comparison.tsv", "GO_significant_term_change_counts.tsv", "GO_shared_up_terms.tsv",
  "GO_shared_up_term_comparison.tsv", "GO_selected_term_status.tsv", "GO_RNA_contributing_genes.tsv",
  "GO_Protein_contributing_genes.tsv", "GO_shared_contributing_genes.tsv", "GO_shared_gene_summary.tsv",
  "GO_shared_contributing_gene_comparison.tsv", "RNA_up_GO_top10.tsv", "Protein_up_GO_top10.tsv")),
  figure(c("RNA_up_GO_enrichment.png", "RNA_up_GO_enrichment.pdf", "Protein_up_GO_enrichment.png", "Protein_up_GO_enrichment.pdf")),
  document(c("PANTHER_export_manifest.tsv", "PANTHER_table_headers.tsv", "PANTHER_mapping_summary.tsv",
             "PANTHER_JSON_QC.tsv", "PANTHER_term_count_QC.tsv", "PANTHER_selected_term_QC.tsv", "PANTHER_root_term_QC.tsv", "GO_revision_summary.tsv", "sessionInfo_enrichment.txt")))
if (any(file.exists(outputs))) stop("Enrichment review outputs already exist; do not overwrite:\n", paste(outputs[file.exists(outputs)], collapse = "\n"))
if (dir.exists(output_dir)) stop("Version 3 output folder already exists: ", output_dir)
read_ids <- function(path) {
  x <- str_trim(read_lines(path))
  stopifnot(length(x) > 0, !anyNA(x), all(nzchar(x)), !anyDuplicated(x))
  x
}
foreground <- setNames(lapply(input_enrichment(foreground_names), read_ids), analyses)
background <- setNames(lapply(input_enrichment(background_names), read_ids), analyses)
for (nm in analyses) stopifnot(all(foreground[[nm]] %in% background[[nm]]))
for (nm in analyses[1:2]) {
  stopifnot(setequal(foreground[[nm]], read_ids(file.path(old_dir, foreground_names[[nm]]))),
            setequal(background[[nm]], read_ids(file.path(old_dir, background_names[[nm]]))))
}
stopifnot(identical(as.integer(lengths(foreground)), as.integer(private$submitted_foreground)),
          identical(as.integer(lengths(background)), as.integer(private$submitted_background)))
manifest <- tibble(analysis = rep(analyses, 2), type = rep(c("Table", "JSON with user input IDs"), each = 4),
                   path = unname(c(table_paths, json_paths))) |>
  mutate(md5 = unname(tools::md5sum(path)), bytes = file.info(path)$size)
stopifnot(!anyDuplicated(manifest$md5))

# 2. Read PANTHER tables using the original eight-column format.
# Preserve metadata verbatim for review, rather than assuming a header schema.
read_panther <- function(path) {
  lines <- read_lines(path)
  header <- which(startsWith(str_trim(lines), "GO biological process complete"))
  stopifnot(length(header) == 1)
  x <- read_tsv(path, skip = header,
    col_names = c("go_term", "background_count", "observed_count", "expected_count",
                  "direction", "fold_enrichment_raw", "p_value_raw", "FDR_raw"),
    col_types = "ciidcccc", show_col_types = FALSE)
  if (nrow(problems(x))) { print(problems(x)); stop("PANTHER table parse problems: ", path) }
  stopifnot(nrow(x) > 0)
  list(data = x, header = lines[seq_len(header)])
}
imports <- lapply(table_paths, read_panther)
headers <- imap_dfr(imports, ~tibble(analysis = .y, line = seq_along(.x$header), text = .x$header))
# The screenshots verified these protein counts; RNA-up counts are historical
# values recorded in the original script. RNA-down mapped counts are not assumed.
mapping_summary <- tibble(analysis = analyses, submitted_foreground = as.integer(lengths(foreground)),
  mapped_foreground = as.integer(private$mapped_foreground),
  submitted_background = as.integer(lengths(background)), mapped_background = as.integer(private$mapped_background),
  source = c("Original script 07 plot subtitle", "Original RNA export retained; counts not recorded here",
             rep("PANTHER results screenshots, 27 November 2026", 2))) |>
  mutate(unmapped_foreground = if_else(analysis %in% c("Protein_up", "Protein_down"),
                                     submitted_foreground - mapped_foreground, NA_integer_),
         unmapped_background = if_else(analysis %in% c("Protein_up", "Protein_down"),
                                     submitted_background - mapped_background, NA_integer_))
# Check explicit GO release in saved headers if present. Absence of the date
# is reported, not silently interpreted as verification of the export metadata.
header_check <- headers |> group_by(analysis) |> summarise(
  release_2026_04_28_in_header = any(str_detect(text, fixed("2026-04-28"))), .groups = "drop")
print(header_check)
mapping_summary <- left_join(mapping_summary, header_check, by = "analysis")
go_all <- bind_rows(lapply(imports, `[[`, "data"), .id = "analysis") |>
  mutate(go_id = str_extract(go_term, "GO:[0-9]{7}"),
         term_name = str_remove(go_term, " \\(GO:[0-9]{7}\\)$"),
         direction = str_trim(direction),
         p_value = as.numeric(p_value_raw), FDR = as.numeric(FDR_raw),
         fold_enrichment = as.numeric(if_else(str_detect(fold_enrichment_raw, "[<>]"),
                                              NA_character_, fold_enrichment_raw)))
go_terms <- go_all |> filter(!is.na(go_id)) |> distinct()
stopifnot(!anyDuplicated(go_terms[c("analysis", "go_id")]),
          all(is.finite(go_terms$FDR)), all(go_terms$FDR >= 0 & go_terms$FDR <= 1),
          all(is.finite(go_terms$p_value)), all(is.finite(go_terms$observed_count)))
go_summary <- go_terms |> group_by(analysis) |> summarise(total_terms = n(),
  significant_over = sum(FDR < alpha & direction == "+"),
  significant_under = sum(FDR < alpha & direction == "-"), .groups = "drop")
go_significant <- go_terms |> filter(FDR < alpha, direction == "+")
stopifnot(all(is.finite(go_significant$fold_enrichment)))
print(go_summary, n = Inf)

# 3. Compare significant GO term membership and FDR with original results.
old_significant <- read_tsv(old_significant_path, show_col_types = FALSE)
term_comparison <- function(old, new, keys) {
  stopifnot(!anyDuplicated(old[keys]), !anyDuplicated(new[keys]))
  full_join(mutate(old, original_present = TRUE), mutate(new, revised_present = TRUE),
            by = keys, suffix = c("_original", "_revised"), relationship = "one-to-one") |>
    mutate(status = case_when(is.na(original_present) ~ "Gained", is.na(revised_present) ~ "Lost", TRUE ~ "Retained"),
           original_present = coalesce(original_present, FALSE), revised_present = coalesce(revised_present, FALSE))
}
term_fields <- function(x) x |> select(analysis, go_id, term_name, observed_count, fold_enrichment, FDR)
term_changes <- term_comparison(term_fields(old_significant), term_fields(go_significant), c("analysis", "go_id"))
stopifnot(all(term_changes$status[term_changes$analysis %in% analyses[1:2]] == "Retained"))
change_counts <- term_changes |> count(analysis, status, name = "n") |>
  complete(analysis = analyses, status = c("Gained", "Lost", "Retained"), fill = list(n = 0L))
print(change_counts, n = Inf)
shared_up_terms <- go_significant |> filter(analysis == "RNA_up") |>
  select(go_id, term_name, RNA_count = observed_count, RNA_enrichment = fold_enrichment, RNA_FDR = FDR) |>
  inner_join(go_significant |> filter(analysis == "Protein_up") |>
               select(go_id, Protein_count = observed_count, Protein_enrichment = fold_enrichment, Protein_FDR = FDR),
             by = "go_id", relationship = "one-to-one") |> arrange(Protein_FDR)
old_shared <- read_tsv(old_shared_path, show_col_types = FALSE)
shared_changes <- term_comparison(old_shared, shared_up_terms, "go_id")
selected_status <- tibble(go_id = target_go_ids) |>
  left_join(go_terms |> filter(analysis == "RNA_up") |> select(go_id, term_name, RNA_FDR = FDR, RNA_direction = direction), by = "go_id") |>
  left_join(go_terms |> filter(analysis == "Protein_up") |> select(go_id, Protein_FDR = FDR, Protein_direction = direction), by = "go_id") |>
  mutate(shared_significant = go_id %in% shared_up_terms$go_id)
print(shared_up_terms, n = Inf, width = Inf)
print(selected_status, width = Inf)
# Only previously selected terms still significantly overrepresented in BOTH
# assays can enter the revised contributor analysis. Do not select replacements.
retained_targets <- selected_status$go_id[selected_status$shared_significant]

# 4. Validate JSON against the submitted lists and table counts.
# Reuse original JSON nesting and mapped_id field; verify contributor membership.
extract_go_results <- function(path) {
  obj <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  groups <- obj$overrepresentation$group
  stopifnot(length(groups) > 0)
  results <- lapply(groups, function(group) {
    r <- group$result
    if ("input_list" %in% names(r)) list(r) else r
  })
  unlist(results, recursive = FALSE, use.names = FALSE)
}
json_results <- lapply(json_paths, extract_go_results)
extract_ids <- function(results) {
  rows <- lapply(results, function(r) {
    id <- r$term$id
    if (length(id) != 1L || is.na(id) || !grepl("^GO:[0-9]{7}$", id)) return(NULL)
    ids <- as.character(unlist(r$input_list$mapped_id_list$mapped_id, use.names = FALSE))
    ids <- str_trim(ids)
    ids <- unique(ids[!is.na(ids) & nzchar(ids)])
    tibble(go_id = rep(id, length(ids)), input_id = ids)
  })
  bind_rows(tibble(go_id = character(), input_id = character()), bind_rows(rows)) |> distinct()
}
json_ids <- lapply(json_results, extract_ids)
# Statistical counts and the number of submitted identifiers are different units.
# The authorised local audit documents the candidate many-to-one mapping.
# Direct historical mapping and peptide-level evidence remain unverified.
mapping_pair_ids <- private$mapping_pair_ids
extract_stats <- function(results) {
  map_dfr(results, function(r) {
    id <- r$term$id
    if (length(id) != 1L || is.na(id) || !grepl("^GO:[0-9]{7}$", id)) return(NULL)
    x <- r$input_list
    stopifnot(length(x$number_in_list) == 1L)
    numeric_field <- function(y) {
      if (length(y) != 1L) return(NA_real_)
      suppressWarnings(as.numeric(y))
    }
    tibble(go_id = id, statistical_count = as.integer(x$number_in_list),
      json_FDR = numeric_field(x$fdr), json_p_value = numeric_field(x$pValue),
      json_fold = numeric_field(x$fold_enrichment),
      json_fold_raw = if (length(x$fold_enrichment) == 1L) as.character(x$fold_enrichment) else NA_character_,
      json_direction = if (length(x$plus_minus) == 1L) as.character(x$plus_minus) else NA_character_)
  })
}
# Match the resolution of the original printed number, including trailing
# zeros and scientific notation. Half a unit in the last displayed digit
# is the rounding interval; the extra term is floating-point error only.
printed_agrees <- function(raw, value) {
  raw <- str_trim(raw)
  parts <- str_match(raw, "^([+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+))(?:[eE]([+-]?[0-9]+))?$")
  mantissa <- parts[, 2]
  exponent <- as.numeric(coalesce(parts[, 3], "0"))
  digits <- if_else(str_detect(mantissa, fixed(".")),
                    nchar(str_extract(mantissa, "(?<=\\.)[0-9]*$")), 0L)
  printed <- suppressWarnings(as.numeric(raw))
  half_unit <- 0.5 * 10^(exponent - digits)
  epsilon <- 8 * .Machine$double.eps * pmax(abs(printed), abs(value), half_unit)
  coalesce(is.finite(printed) & is.finite(value) & is.finite(half_unit) &
             abs(printed - value) <= half_unit + epsilon, FALSE)
}
# PANTHER can print a fold as a bound (e.g. < 0.01) rather than a number.
# If both exports give the same bound, compare the bounds, not invented values.
# If the JSON gives a numeric value, require it to satisfy the printed bound.
fold_agrees <- function(raw, value, json_raw) {
  raw <- str_remove_all(raw, "\\s+")
  json_raw <- str_remove_all(json_raw, "\\s+")
  bound <- str_match(raw, "^([<>])([0-9]*\\.?[0-9]+)$")
  json_bound <- str_match(json_raw, "^([<>])([0-9]*\\.?[0-9]+)$")
  cutoff <- as.numeric(bound[, 3])
  same_bound <- coalesce(bound[, 2] == json_bound[, 2] &
                            cutoff == as.numeric(json_bound[, 3]), FALSE)
  within_bound <- coalesce(is.finite(value) &
      ((bound[, 2] == "<" & value < cutoff) | (bound[, 2] == ">" & value > cutoff)), FALSE)
  if_else(is.na(bound[, 1]), printed_agrees(raw, value), same_bound | within_bound)
}
# Lightweight checks of the comparison logic; independent of local data.
stopifnot(all(printed_agrees(c("3.21E-01", "0.123", "4.56E-02", "0.72", "0.50", "0.68"),
                            c(.3208, .1232, .04562, .7152, .5042, .6752))),
          !printed_agrees("1.00E-10", 1.1e-10),
          all(fold_agrees(c("< 0.01", ">100"), c(.004, NA_real_), c("0.004", "> 100"))))
# GO:0008150 is the biological process ontology root, present in each text
# export but absent from each contributor JSON in the user's v2 audit.
# https://amigo.geneontology.org/amigo/term/GO:0008150
# Preserve its table values and mark its contributor QC as not applicable.
# No other missing GO ID is permitted by this exception.
term_count_qc <- map_dfr(analyses, function(nm) {
  ids <- json_ids[[nm]]
  stats <- extract_stats(json_results[[nm]])
  stopifnot(!anyDuplicated(stats$go_id))
  counts <- ids |> group_by(go_id) |> summarise(
    json_count = n_distinct(input_id),
    both_mapping_pair_ids = all(mapping_pair_ids %in% input_id), .groups = "drop")
  actual <- go_terms |> filter(analysis == nm) |>
    select(go_id, observed_count, FDR, FDR_raw, p_value, p_value_raw,
           fold_enrichment, fold_enrichment_raw, direction)
  full_join(actual, stats, by = "go_id", relationship = "one-to-one") |>
    full_join(counts, by = "go_id", relationship = "one-to-one") |>
    mutate(analysis = nm, json_count = coalesce(json_count, 0L),
      both_mapping_pair_ids = coalesce(both_mapping_pair_ids, FALSE),
      table_only_root = go_id == "GO:0008150" & !is.na(observed_count) &
        is.na(statistical_count) & json_count == 0L,
      statistical_count_agrees = !is.na(observed_count) & !is.na(statistical_count) &
        observed_count == statistical_count,
      FDR_rounding_agrees = printed_agrees(FDR_raw, json_FDR),
      p_value_rounding_agrees = printed_agrees(p_value_raw, json_p_value),
      fold_rounding_agrees = fold_agrees(fold_enrichment_raw, json_fold, json_fold_raw),
      significance_agrees = coalesce((FDR < alpha) == (json_FDR < alpha), FALSE),
      statistical_values_agree = FDR_rounding_agrees & p_value_rounding_agrees &
        !is.na(direction) & !is.na(json_direction) & direction == json_direction &
        fold_rounding_agrees & significance_agrees,
      mapping_pair_adjustment = nm == "RNA_up" & both_mapping_pair_ids,
      adjusted_identifier_count = json_count - as.integer(mapping_pair_adjustment),
      raw_count_difference = json_count - statistical_count,
      adjusted_count_difference = adjusted_identifier_count - statistical_count,
      count_agrees = statistical_count_agrees & !is.na(adjusted_count_difference) &
        adjusted_count_difference == 0L, .before = 1)
})
root_qc <- term_count_qc |> filter(table_only_root)
print(root_qc |> select(analysis, go_id, observed_count, FDR, direction), n = Inf)
json_qc <- map_dfr(analyses, function(nm) {
  ids <- json_ids[[nm]]
  qc <- term_count_qc |> filter(analysis == nm)
  tibble(analysis = nm, json_term_results = length(json_results[[nm]]),
    unique_contributing_ids = n_distinct(ids$input_id),
    contributing_ids_outside_foreground = length(setdiff(ids$input_id, foreground[[nm]])),
    json_go_ids_without_table_term = sum(is.na(qc$observed_count)),
    table_go_ids_without_json_term = sum(is.na(qc$statistical_count)),
    documented_table_only_root = sum(qc$table_only_root),
    unexpected_table_go_ids_without_json_term = sum(is.na(qc$statistical_count) & !qc$table_only_root),
    terms_with_statistical_count_mismatch = sum(!qc$statistical_count_agrees & !qc$table_only_root),
    terms_with_statistical_value_mismatch = sum(!qc$statistical_values_agree & !qc$table_only_root),
    terms_with_FDR_rounding_mismatch = sum(!qc$FDR_rounding_agrees & !qc$table_only_root),
    terms_with_p_value_rounding_mismatch = sum(!qc$p_value_rounding_agrees & !qc$table_only_root),
    terms_with_fold_rounding_mismatch = sum(!qc$fold_rounding_agrees & !qc$table_only_root),
    terms_with_significance_mismatch = sum(!qc$significance_agrees & !qc$table_only_root),
    terms_with_different_contributor_counts = sum(qc$raw_count_difference != 0, na.rm = TRUE),
    terms_with_mapping_pair_adjustment = sum(qc$mapping_pair_adjustment),
    terms_with_unexplained_count_mismatch = sum(!qc$count_agrees & !qc$table_only_root))
})
print(json_qc, width = Inf)
# An exception is permitted only for this known pair in RNA-up, with exactly
# the documented pattern. No other count discrepancy is suppressed.
pattern_ok <- with(filter(term_count_qc, analysis == "RNA_up", statistical_count_agrees),
  sum(mapping_pair_adjustment) == private$expected_adjustments &&
  all(!is.na(raw_count_difference)) &&
  all(raw_count_difference == as.integer(mapping_pair_adjustment)))
if (!pattern_ok || any(json_qc$contributing_ids_outside_foreground > 0 |
    json_qc$terms_with_unexplained_count_mismatch > 0 | json_qc$terms_with_statistical_value_mismatch > 0)) {
  warning("Unexplained JSON/table or foreground mismatch. Inspect term QC.", call. = FALSE)
}
selected_qc <- term_count_qc |>
  filter(analysis %in% c("RNA_up", "Protein_up"), go_id %in% retained_targets) |>
  select(analysis, go_id, observed_count, statistical_count, json_count,
         mapping_pair_adjustment, adjusted_identifier_count, statistical_count_agrees, statistical_values_agree, count_agrees)
print(selected_qc, width = Inf)
# Do not extract contributing genes for a term with a missing or inconsistent
# JSON count. Explicitly record the failure, rather than silently dropping it.
valid_targets <- retained_targets[vapply(retained_targets, function(id) {
  qc <- selected_qc |> filter(go_id == id)
  pattern_ok && nrow(qc) == 2 && all(!is.na(qc$count_agrees) & qc$count_agrees & qc$statistical_values_agree)
}, logical(1))]
selected_status <- selected_status |> mutate(contributors_count_verified = go_id %in% valid_targets)

# 5. Match contributors to the original RNA effects and primary protein effects.
state <- readRDS(state_path)
stopifnot(all(c("rna_one", "matched") %in% names(state)))
rna_lookup <- state$rna_one |> transmute(input_id = stable_id, gene_symbol,
                                       RNA_log2FC = log2FoldChange, RNA_padj = padj)
protein_lookup <- read_tsv(input_enrichment("protein_lookup.tsv"), show_col_types = FALSE) |>
  select(input_id, gene_symbol, Protein_VSN_difference, Protein_BH)
stopifnot(!anyNA(rna_lookup$input_id), !anyNA(protein_lookup$input_id),
          !anyDuplicated(rna_lookup$input_id), !anyDuplicated(protein_lookup$input_id))
with_term_names <- function(nm) json_ids[[nm]] |> filter(go_id %in% valid_targets) |>
  left_join(go_terms |> filter(analysis == nm) |> select(go_id, term_name), by = "go_id")
rna_go_expression <- with_term_names("RNA_up") |>
  left_join(rna_lookup, by = "input_id", relationship = "many-to-one") |>
  mutate(in_foreground = input_id %in% foreground$RNA_up,
         passes_selection = coalesce(RNA_padj < alpha & RNA_log2FC > 0, FALSE))
protein_go_expression <- with_term_names("Protein_up") |>
  left_join(protein_lookup, by = "input_id", relationship = "many-to-one") |>
  mutate(in_foreground = input_id %in% foreground$Protein_up,
         passes_selection = coalesce(Protein_BH < alpha & Protein_VSN_difference > protein_vsn_cut, FALSE))
valid_contributors <- function(x) x |> filter(!is.na(gene_symbol), gene_symbol != "", in_foreground, passes_selection)
shared_go_genes <- valid_contributors(rna_go_expression) |>
  select(go_id, term_name, gene_symbol, Ensembl_ID = input_id, RNA_log2FC, RNA_padj) |>
  inner_join(valid_contributors(protein_go_expression) |>
               select(go_id, gene_symbol, UniProt_ID = input_id, Protein_VSN_difference, Protein_BH),
             by = c("go_id", "gene_symbol"), relationship = "one-to-one") |>
  mutate(in_matched = gene_symbol %in% state$matched$gene_symbol,
    protein_attribution_caution = gene_symbol %in% private$attribution_symbols) |> arrange(term_name, gene_symbol)
stopifnot(all(shared_go_genes$in_matched))
shared_gene_summary <- shared_go_genes |> group_by(go_id, term_name) |>
  summarise(shared_genes = n_distinct(gene_symbol), .groups = "drop")
old_genes <- read_tsv(old_genes_path, show_col_types = FALSE)
shared_gene_changes <- term_comparison(old_genes, shared_go_genes, c("go_id", "gene_symbol"))
contributors_pass <- function(x) all(!is.na(x$gene_symbol) & nzchar(x$gene_symbol) & x$in_foreground & x$passes_selection)
summary <- tibble(original_shared_up_terms = nrow(old_shared), revised_shared_up_terms = nrow(shared_up_terms),
  original_unique_shared_genes = n_distinct(old_genes$gene_symbol), revised_unique_shared_genes = n_distinct(shared_go_genes$gene_symbol),
  original_selected_terms = length(target_go_ids), revised_significant_selected_terms = length(retained_targets),
  selected_terms_with_verified_counts = length(valid_targets),
  all_json_checks_pass_with_documented_exception = pattern_ok &&
    all(json_qc$contributing_ids_outside_foreground == 0 & json_qc$json_go_ids_without_table_term == 0 &
        json_qc$unexpected_table_go_ids_without_json_term == 0 & json_qc$terms_with_unexplained_count_mismatch == 0 &
        json_qc$terms_with_statistical_value_mismatch == 0),
  historical_mapping_directly_verified = FALSE,
  pair_protein_attribution_verified = FALSE,
  selected_contributor_checks_pass = length(valid_targets) == length(retained_targets) &&
    contributors_pass(rna_go_expression) && contributors_pass(protein_go_expression))
print(shared_gene_summary, width = Inf)
print(shared_go_genes, n = Inf, width = Inf)
print(summary, width = Inf)

# 6. Reproduce the original top-10 upregulated GO visualisations.
# The subtitle derives submitted counts from the lists; mapped counts are
# separately reported with provenance in PANTHER_mapping_summary.tsv.
top_terms <- function(nm) go_significant |> filter(analysis == nm, go_id != "GO:0008150") |>
  arrange(FDR, p_value, go_id) |> slice_head(n = 10)
rna_top <- top_terms("RNA_up"); protein_top <- top_terms("Protein_up")
plot_enrichment <- function(data, nm, title, contrast) {
  subtitle <- paste0(contrast, " | ", length(foreground[[nm]]), " submitted foreground IDs | ",
                     length(background[[nm]]), " submitted background IDs")
  if (!nrow(data)) return(ggplot() + annotate("text", x = 0, y = 0, label = "No significantly overrepresented GO terms") +
                           labs(title = title, subtitle = subtitle) + theme_void())
  plot_data <- data |> mutate(term_label = paste0(term_name, " (", go_id, ")"),
    term_label = factor(term_label, levels = rev(term_label)), neg_log10_FDR = -log10(pmax(FDR, .Machine$double.xmin)))
  ggplot(plot_data, aes(fold_enrichment, term_label, size = observed_count, colour = neg_log10_FDR)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey65") + geom_point(alpha = 0.9) +
    scale_colour_gradient(low = "#56B4E9", high = "#D55E00", name = expression(-log[10](FDR))) +
    scale_size_continuous(range = c(3, 10), name = "Observed count") +
    scale_y_discrete(labels = function(x) str_wrap(x, width = 42)) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
    labs(title = title, subtitle = subtitle, x = "Fold enrichment", y = NULL) +
    theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"),
      axis.text.y = element_text(size = 10, colour = "black"), legend.title = element_text(face = "bold"),
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))
}
rna_plot <- plot_enrichment(rna_top, "RNA_up", "GO enrichment of increased RNA expression", "4d vs 0h")
protein_plot <- plot_enrichment(protein_top, "Protein_up", "GO enrichment of increased protein abundance", "4d drug vs DMSO")

# All computations precede writing; never modify the original inputs/outputs.
result_tables <- list(GO_all_combined = go_all, GO_significant_overrepresented = go_significant,
  GO_results_summary = go_summary, GO_significant_term_comparison = term_changes,
  GO_significant_term_change_counts = change_counts, GO_shared_up_terms = shared_up_terms,
  GO_shared_up_term_comparison = shared_changes, GO_selected_term_status = selected_status,
  GO_RNA_contributing_genes = rna_go_expression, GO_Protein_contributing_genes = protein_go_expression,
  GO_shared_contributing_genes = shared_go_genes, GO_shared_gene_summary = shared_gene_summary,
  GO_shared_contributing_gene_comparison = shared_gene_changes, RNA_up_GO_top10 = rna_top, Protein_up_GO_top10 = protein_top)
for (d in unique(dirname(outputs))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
for (nm in names(result_tables)) write_tsv(result_tables[[nm]], enrichment(paste0(nm, ".tsv")))
qc_tables <- list(PANTHER_export_manifest = manifest, PANTHER_table_headers = headers,
  PANTHER_mapping_summary = mapping_summary, PANTHER_JSON_QC = json_qc,
  PANTHER_term_count_QC = term_count_qc, PANTHER_selected_term_QC = selected_qc,
  PANTHER_root_term_QC = root_qc,
  GO_revision_summary = summary)
for (nm in names(qc_tables)) write_tsv(qc_tables[[nm]], document(paste0(nm, ".tsv")))
for (extension in c("png", "pdf")) {
  ggsave(figure(paste0("RNA_up_GO_enrichment.", extension)), rna_plot, width = 10, height = 6.5, dpi = 300, bg = "white")
  ggsave(figure(paste0("Protein_up_GO_enrichment.", extension)), protein_plot, width = 10, height = 6.5, dpi = 300, bg = "white")
}
writeLines(capture.output(sessionInfo()), document("sessionInfo_enrichment.txt"))
stopifnot(all(file.exists(outputs)))
cat("Module 4B enrichment review outputs saved under ", output_dir, "\n", sep = "")
if (!summary$all_json_checks_pass_with_documented_exception || !summary$selected_contributor_checks_pass) {
  cat("REVIEW REQUIRED: contributor validation did not fully pass. Do not adopt results yet.\n")
} else cat("Count and contributor checks passed with documented configured mapping-pair and table-only root exceptions. Historical mapping and peptide-level attribution remain unverified. Inspect comparisons before adopting results.\n")
