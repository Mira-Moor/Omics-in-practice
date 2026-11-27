# Execute revised Module 4B scripts 01-04 in order from the project root.
# Use Rscript --vanilla scripts_revised/run_matching.R for an independent session.
script_files <- file.path("scripts_revised", c(
  "01_import_and_inspect.R", "02_identifier_harmonization.R",
  "03_proteomics_preparation.R", "04_rna_protein_matching.R"))
stopifnot(all(file.exists(script_files)))
for (script_file in script_files) {
  message("Running: ", script_file)
  source(script_file, local = TRUE)
}
