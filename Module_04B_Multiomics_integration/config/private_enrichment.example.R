# Template only. Copy to private_enrichment.R and fill from authorised local audit.
# The private file must not be committed. Order: RNA_up, RNA_down, Protein_up, Protein_down.
list(
  target_go_ids = character(),
  submitted_foreground = rep(NA_integer_, 4L),
  submitted_background = rep(NA_integer_, 4L),
  mapped_foreground = rep(NA_integer_, 4L),
  mapped_background = rep(NA_integer_, 4L),
  mapping_pair_ids = character(),
  expected_adjustments = NA_integer_,
  attribution_symbols = character()
)
