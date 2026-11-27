# Module 2 extension for Module 4B
# Differential expression: 4d versus 0h

.libPaths(c("R_library", .libPaths()))

library(DESeq2)
library(data.table)

# 1. Import original counts and metadata

counts_df <- fread(
  "data/gene_counts.tsv",
  data.table = FALSE,
  check.names = FALSE
)

metadata <- fread(
  "metadata/sample_metadata.tsv",
  data.table = FALSE
)

# 2. Prepare count matrix

gene_ids <- counts_df[[1]]

counts <- as.matrix(
  counts_df[, -1, drop = FALSE]
)

rownames(counts) <- gene_ids
mode(counts) <- "numeric"

# 3. Verify and align samples

stopifnot(!anyDuplicated(rownames(counts)))
stopifnot(!anyDuplicated(metadata$sample))
stopifnot(all(counts >= 0))
stopifnot(all(counts == round(counts)))
stopifnot(setequal(colnames(counts), metadata$sample))

metadata <- metadata[
  match(colnames(counts), metadata$sample),
]

rownames(metadata) <- metadata$sample

stopifnot(
  identical(colnames(counts), metadata$sample)
)

# 4. Reproduce original experimental design

metadata$condition <- factor(
  metadata$condition,
  levels = c(
    "0h", "6h", "1d", "2d",
    "3d", "4d", "7d", "8d"
  )
)

metadata$replicate <- factor(metadata$replicate)

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = metadata,
  design = ~ condition
)

# 5. Apply original gene filtering

keep <- rowSums(counts(dds) >= 10) >= 3

dds <- dds[keep, ]

print(dim(dds))

# 6. Fit original DESeq2 model

dds <- DESeq(dds)

print(resultsNames(dds))

# 7. Extract 4d versus 0h results

res_4d <- results(
  dds,
  contrast = c("condition", "4d", "0h"),
  alpha = 0.05
)

# 8. Apply original apeglm shrinkage

res_4d_shrunk <- lfcShrink(
  dds,
  coef = "condition_4d_vs_0h",
  type = "apeglm"
)

# 9. Prepare complete results table

res_4d_df <- as.data.frame(res_4d)

res_4d_df$gene_id <- rownames(res_4d_df)

res_4d_df$log2FC_shrunk <-
  res_4d_shrunk$log2FoldChange

res_4d_df <- res_4d_df[
  order(res_4d_df$padj, na.last = TRUE),
]

# 10. Export results

fwrite(
  res_4d_df,
  "results/DE_4d_vs_0h.tsv",
  sep = "\t",
  na = "NA"
)

# 11. Save fitted model for future use

saveRDS(
  dds,
  "results/dds_fitted.rds"
)

# 12. Verify results

print(dim(res_4d_df))

summary(res_4d)

print(
  res_4d_df[
    res_4d_df$gene_id == "ENSG00000108312.17",
  ]
)

writeLines(
  capture.output(sessionInfo()),
  "results/sessionInfo_4d_vs_0h.txt"
)
