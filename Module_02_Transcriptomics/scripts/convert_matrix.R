
library(Matrix)
library(data.table)

# Location of STARsolo output
matrix_dir <- "results/starsolo/Solo.out/Gene/raw"

# Read the UMI-deduplicated count matrix
mat_sparse <- readMM(
  file.path(matrix_dir, "umiDedup-1MM_Directional.mtx")
)

# Read gene identifiers
features <- fread(
  file.path(matrix_dir, "features.tsv"),
  header = FALSE
)

# Read sample barcodes
barcodes <- fread(
  file.path(matrix_dir, "barcodes.tsv"),
  header = FALSE
)

# Verify matrix dimensions
stopifnot(nrow(mat_sparse) == nrow(features))
stopifnot(ncol(mat_sparse) == nrow(barcodes))

# Convert sparse matrix into a regular table
mat <- as.data.frame(as.matrix(mat_sparse))

# Add sample barcodes as column names
colnames(mat) <- barcodes[[1]]

# Add gene identifiers as the first column
mat <- data.frame(
  gene_id = features[[1]],
  mat,
  check.names = FALSE
)

# Export count matrix
fwrite(
  mat,
  file = "results/umi_counts.txt",
  sep = "\t",
  quote = FALSE
)

cat("Count matrix exported successfully!\n")
  
