# Module 2: publication-style RNA volcano plots from existing DESeq2 exports.
# Run from brbseq/downstream; no model fitting or modification of input tables.
.libPaths(c("R_library", .libPaths()))
library(data.table)
library(ggplot2)
library(ggrepel)

alpha <- 0.05
lfc_cut <- 1
seed <- 123
n_labels <- 3L  # per direction, excluding UBTF; set to 0 for UBTF only
ubtf_id <- "ENSG00000108312"
stable_id <- function(x) sub("\\.[0-9]+$", "", x)
outdir <- "figures/volcano_review"

annotation <- fread("metadata/gene_annotation.tsv", data.table = FALSE)
stopifnot(all(c("gene_id", "gene_symbol") %in% names(annotation)))
annotation <- unique(annotation[, c("gene_id", "gene_symbol")])
annotation <- annotation[!is.na(annotation$gene_id) & nzchar(annotation$gene_id) &
                           !is.na(annotation$gene_symbol) & nzchar(annotation$gene_symbol), ]
# Accept only IDs that map to one distinct symbol. Prefer exact versioned
# matches; use a stable-ID fallback only where the symbol is unambiguous.
unique_mapping <- function(ids, symbols) {
  pairs <- unique(data.frame(id = ids, symbol = symbols, stringsAsFactors = FALSE))
  ambiguous <- duplicated(pairs$id) | duplicated(pairs$id, fromLast = TRUE)
  pairs[!ambiguous, , drop = FALSE]
}
exact_map <- unique_mapping(annotation$gene_id, annotation$gene_symbol)
stable_map <- unique_mapping(stable_id(annotation$gene_id), annotation$gene_symbol)

prepare <- function(path, effect_col, contrast) {
  d <- fread(path, data.table = FALSE)
  stopifnot(all(c("gene_id", "padj", effect_col) %in% names(d)),
            !anyNA(d$gene_id), !anyDuplicated(d$gene_id),
            is.numeric(d$padj), is.numeric(d[[effect_col]]),
            all(is.na(d$padj) | (d$padj >= 0 & d$padj <= 1)))
  d$effect <- d[[effect_col]]
  d$stable_id <- stable_id(d$gene_id)
  d$gene_symbol <- exact_map$symbol[match(d$gene_id, exact_map$id)]
  d$mapping <- ifelse(is.na(d$gene_symbol), "Unmapped", "Exact")
  fallback <- is.na(d$gene_symbol)
  d$gene_symbol[fallback] <- stable_map$symbol[match(d$stable_id[fallback], stable_map$id)]
  d$mapping[fallback & !is.na(d$gene_symbol)] <- "Stable ID"
  d$plot_label <- ifelse(is.na(d$gene_symbol), d$gene_id, d$gene_symbol)
  usable <- is.finite(d$effect) & is.finite(d$padj)
  cat("\n", contrast, ": ", sum(!usable), " rows with unavailable effect or adjusted p-value omitted\n", sep = "")
  d <- d[usable, ]
  stopifnot(nrow(d) > 0)
  d$status <- ifelse(d$padj < alpha & d$effect >= lfc_cut, "Increased",
                     ifelse(d$padj < alpha & d$effect <= -lfc_cut, "Decreased", "Does not meet both thresholds"))
  # Match the original 6h and Module 4A plotting convention. Only the plotted
  # y coordinate is floored; the statistical classification uses stored padj.
  d$neg_log10_padj <- -log10(pmax(d$padj, .Machine$double.xmin))
  d$status <- factor(d$status, levels = c("Decreased", "Increased", "Does not meet both thresholds"))
  cat("Plotted rows:", nrow(d), "\n")
  print(table(d$status))
  cat("Adjusted p-values below display floor:", sum(d$padj < .Machine$double.xmin), "\n")
  cat("Gene symbol mapping (plotted rows):\n")
  print(table(factor(d$mapping, levels = c("Exact", "Stable ID", "Unmapped"))))
  if (contrast == "6h vs 0h" && "status" %in% names(fread(path, nrows = 0))) {
    original <- fread(path, data.table = FALSE, select = c("gene_id", "status"))
    expected <- c("Decreased" = "Lower at 6h", "Increased" = "Higher at 6h",
                  "Does not meet both thresholds" = "Not significant")
    stopifnot(all(original$status[match(d$gene_id, original$gene_id)] == unname(expected[as.character(d$status)])))
    cat("6h classification agrees with original export for all plotted rows.\n")
  }
  ubtf <- d[d$stable_id == ubtf_id, ]
  if (nrow(ubtf) != 1L || !identical(ubtf$gene_symbol, "UBTF")) {
    stop("Expected exactly one UBTF row with an unambiguous UBTF symbol; inspect annotation before plotting.")
  }
  print(ubtf[, c("gene_id", "gene_symbol", "effect", "padj", "status")])
  d
}

six <- prepare("results/DE_6h_vs_0h.tsv", "log2FoldChange", "6h vs 0h")
four <- prepare("results/DE_4d_vs_0h.tsv", "log2FC_shrunk", "4d vs 0h")
# Use identical axes for comparison; preserve all finite plotted points.
xmax <- max(1, ceiling(max(abs(c(six$effect, four$effect)))))
ymax <- max(-log10(alpha), max(c(six$neg_log10_padj, four$neg_log10_padj)))

make_plot <- function(d, contrast) {
  ubtf <- d[d$stable_id == ubtf_id, ]
  candidates <- d[d$stable_id != ubtf_id & !is.na(d$gene_symbol), ]
  # Deterministic labels: smallest padj, then largest absolute effect, then ID.
  labels <- do.call(rbind, lapply(c("Decreased", "Increased"), function(direction) {
    s <- candidates[candidates$status == direction, ]
    s <- s[order(s$padj, -abs(s$effect), s$gene_id), ]
    head(s, n_labels)
  }))
  labels <- rbind(labels, ubtf)
  duplicate_labels <- duplicated(labels$plot_label) | duplicated(labels$plot_label, fromLast = TRUE)
  labels$plot_label[duplicate_labels] <- paste0(labels$plot_label[duplicate_labels], " (", labels$gene_id[duplicate_labels], ")")
  # Draw non-hits first so coloured hits remain visible.
  d <- d[order(d$status != "Does not meet both thresholds"), ]
  counts <- table(d$status)
  clipped <- any(d$padj < .Machine$double.xmin)
  ggplot(d, aes(effect, neg_log10_padj)) +
    geom_point(aes(colour = status), size = 1.5, alpha = 0.65) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = c(Decreased = "#507FA9", Increased = "#C07850",
                                   "Does not meet both thresholds" = "grey75"), drop = FALSE) +
    geom_point(data = ubtf, shape = 21, fill = "#E5C453", colour = "black", size = 3.5) +
    geom_text_repel(data = labels, aes(label = plot_label), seed = seed,
                    colour = "black", size = 3.2, max.overlaps = Inf,
                    show.legend = FALSE, box.padding = 0.4) +
    coord_cartesian(xlim = c(-xmax, xmax), ylim = c(0, ymax * 1.06)) +
    labs(title = paste("Transcriptomics:", contrast),
         subtitle = sprintf("DESeq2 | %d decreased | %d increased", counts["Decreased"], counts["Increased"]),
         x = expression("apeglm-shrunken log"[2]*" fold change"),
         y = expression(-log[10]("adjusted p")), colour = NULL,
         caption = if (clipped) "Adjusted p-values below the numerical display floor are plotted at the floor." else NULL) +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom", plot.caption = element_text(hjust = 0, size = 8))
}

plots <- list(volcano_6h_vs_0h = make_plot(six, "6h vs 0h"),
              volcano_4d_vs_0h = make_plot(four, "4d vs 0h"))
# Never overwrite the original plots or existing review outputs.
paths <- unlist(lapply(names(plots), function(n) file.path(outdir, paste0(n, c(".pdf", ".png")))))
if (any(file.exists(paths))) stop("Review plots already exist; move them before repeating this script.")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
for (n in names(plots)) {
  ggsave(file.path(outdir, paste0(n, ".pdf")), plots[[n]], width = 8, height = 6)
  ggsave(file.path(outdir, paste0(n, ".png")), plots[[n]], width = 8, height = 6, dpi = 300)
}
cat("\nSaved plots to", outdir, "\n")
