

suppressPackageStartupMessages({
  library(Seurat)
  library(DESeq2)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggrepel)
  library(pheatmap)
  library(Matrix)
})

source(file.path("/mnt/d/实验/HDAC10_single_cell_GSE135337/5.富集分析/new",
                 "utils_HDAC10.R"))


LFC_THRESHOLD  <- 0.25   
PADJ_THRESHOLD <- 0.05  
MIN_COUNT      <- 10     
MIN_SAMPLES    <- 10

OUT <- file.path(OUT_ROOT, "03_DEG")
PB_DIR <- file.path(OUT_ROOT, "02_pseudobulk")
logfun <- open_logger(file.path(OUT_ROOT, "logs", "03_DEG.log"))
on.exit(close_logger(logfun), add = TRUE)

logfun("=====================================================================")
logfun("03_DEG_pseudobulk.R  start")
logfun("thresholds: |log2FC| > ", LFC_THRESHOLD, " & padj < ", PADJ_THRESHOLD,
       "; prefilter: counts >= ", MIN_COUNT, " in >= ", MIN_SAMPLES, " samples")
logfun("design: ~ Patient + HDAC10_group ; contrast High vs Low")
logfun("scope: tumor tissue only (pseudobulk from task 2); grouping = global top 5% of all cells")
logfun("=====================================================================")


pb <- readRDS(file.path(PB_DIR, "02_pseudobulk_counts.rds"))
si <- readRDS(file.path(PB_DIR, "02_pseudobulk_sample_info.rds"))
stopifnot(identical(colnames(pb), si$sample_id))

si$group <- factor(si$group, levels = c("Low", "High"))
si$Patient <- factor(si$Patient)
cd <- data.frame(row.names = si$sample_id,
                 Patient = si$Patient,
                 group = si$group,
                 n_cells = si$n_cells,
                 small_group = si$small_group)

logfun("samples: ", ncol(pb), "; genes: ", nrow(pb))
logfun("group sizes: ", paste(names(table(cd$group)), table(cd$group), sep = "=", collapse = ", "))
logfun("patients: ", nlevels(cd$Patient),
       "; patients with both groups: ",
       sum(table(cd$Patient, cd$group)[, "High"] > 0 & table(cd$Patient, cd$group)[, "Low"] > 0))


pb <- as.matrix(pb)
keep <- rowSums(pb >= MIN_COUNT) >= MIN_SAMPLES
logfun(sprintf("prefilter: %d / %d genes kept", sum(keep), length(keep)))

dds <- DESeqDataSetFromMatrix(countData = round(pb[keep, , drop = FALSE]),
                              colData = cd,
                              design = ~ Patient + group)
logfun("design formula: ", paste(deparse(design(dds)), collapse = " "),
       " (coefficients: ", ncol(model.matrix(design(dds), data = as.data.frame(cd))), ")")

t0 <- Sys.time()
dds <- DESeq(dds, quiet = TRUE)
logfun(sprintf("DESeq2 finished in %.1f min",
               as.numeric(difftime(Sys.time(), t0, units = "mins"))))
logfun("size factors range: ", paste(round(range(sizeFactors(dds)), 3), collapse = " - "))

res <- results(dds, contrast = c("group", "High", "Low"), alpha = PADJ_THRESHOLD)
res_df <- as.data.frame(res)
res_df <- tibble::rownames_to_column(res_df, "gene")
res_df <- res_df[order(res_df$padj, -abs(res_df$log2FoldChange), na.last = TRUE), ]

write_table(res_df, OUT, "03_DESeq2_full_results")
saveRDS(res, file.path(OUT, "03_DESeq2_results.rds"))
saveRDS(dds, file.path(OUT, "03_DESeq2_dds.rds"))

logfun(sprintf("results: %d genes tested; padj < %.2f: %d",
               nrow(res_df), PADJ_THRESHOLD, sum(res_df$padj < PADJ_THRESHOLD, na.rm = TRUE)))


res_df$direction <- with(res_df,
  ifelse(!is.na(padj) & padj < PADJ_THRESHOLD & log2FoldChange >  LFC_THRESHOLD, "Up",
  ifelse(!is.na(padj) & padj < PADJ_THRESHOLD & log2FoldChange < -LFC_THRESHOLD, "Down", "NS")))
res_df$significant <- res_df$direction != "NS"

sig <- res_df[res_df$significant, ]
up   <- sig[sig$direction == "Up", ]
down <- sig[sig$direction == "Down", ]

write_table(sig,  OUT, "03_DEG_significant")
write_table(up,   OUT, "03_DEG_up")
write_table(down, OUT, "03_DEG_down")
writeLines(up$gene,   file.path(OUT, "03_DEG_up_symbols.txt"))
writeLines(down$gene, file.path(OUT, "03_DEG_down_symbols.txt"))

summary_tab <- data.frame(
  comparison = "HDAC10_High_vs_Low",
  method = "DESeq2 paired (~Patient + group)",
  n_genes_tested = nrow(res_df),
  n_padj_lt_0.05 = sum(res_df$padj < PADJ_THRESHOLD, na.rm = TRUE),
  n_up   = nrow(up),
  n_down = nrow(down),
  lfc_threshold = LFC_THRESHOLD,
  padj_threshold = PADJ_THRESHOLD,
  n_patients = nlevels(cd$Patient),
  n_samples = ncol(pb)
)
write_table(summary_tab, OUT, "03_DEG_summary")
logfun(sprintf("DEGs (|log2FC| > %.2f & padj < %.2f): %d (Up %d / Down %d)",
               LFC_THRESHOLD, PADJ_THRESHOLD, nrow(sig), nrow(up), nrow(down)))

if (nrow(sig) > 0) {
  logfun("top up: ", paste(head(up$gene, 10), collapse = ", "))
  logfun("top down: ", paste(head(down$gene, 10), collapse = ", "))
}


res_df$neglog10_padj <- -log10(res_df$padj)
res_df$neglog10_padj[!is.finite(res_df$neglog10_padj)] <- NA

top_lab <- res_df %>%
  filter(direction != "NS") %>%
  mutate(score = abs(log2FoldChange) * (-log10(padj))) %>%
  arrange(desc(score)) %>%
  head(20)

p <- ggplot(res_df, aes(x = log2FoldChange, y = neglog10_padj, colour = direction)) +
  geom_point(size = 0.7, alpha = 0.7, na.rm = TRUE) +
  scale_colour_manual(values = c(Up = COL_HIGH, Down = COL_LOW, NS = "grey75"),
                      labels = c(Up = "Up in High", Down = "Down in High", NS = "Not significant")) +
  geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(PADJ_THRESHOLD), linetype = "dashed", colour = "grey40") +
  ggrepel::geom_text_repel(data = top_lab, aes(label = gene), size = 2.6,
                           max.overlaps = 30, show.legend = FALSE) +
  labs(title = "HDAC10 high vs low pseudobulk: volcano",
       subtitle = sprintf("DESeq2 paired design; Up %d, Down %d (|log2FC| > %.2f, padj < %.2f)",
                          nrow(up), nrow(down), LFC_THRESHOLD, PADJ_THRESHOLD),
       x = "log2 fold change (High / Low)", y = "-log10(FDR)", colour = NULL) +
  theme_hdac()
save_plot(p, OUT, "03A_volcano", 8.5, 7)


res_no_hdac <- res_df %>% filter(gene != "HDAC10")
top_lab_no_hdac <- res_no_hdac %>%
  filter(direction != "NS") %>%
  mutate(score = abs(log2FoldChange) * (-log10(padj))) %>%
  arrange(desc(score)) %>%
  head(20)

p <- ggplot(res_no_hdac, aes(x = log2FoldChange, y = neglog10_padj, colour = direction)) +
  geom_point(size = 0.7, alpha = 0.7, na.rm = TRUE) +
  scale_colour_manual(values = c(Up = COL_HIGH, Down = COL_LOW, NS = "grey75"),
                      labels = c(Up = "Up in High", Down = "Down in High", NS = "Not significant")) +
  geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(PADJ_THRESHOLD), linetype = "dashed", colour = "grey40") +
  ggrepel::geom_text_repel(data = top_lab_no_hdac, aes(label = gene), size = 2.6,
                           max.overlaps = 30, show.legend = FALSE) +
  labs(title = "HDAC10 high vs low pseudobulk: volcano (HDAC10 excluded)",
       subtitle = sprintf("HDAC10 removed from plot only; Up %d, Down %d (|log2FC| > %.2f, padj < %.2f)",
                          nrow(up), nrow(down), LFC_THRESHOLD, PADJ_THRESHOLD),
       x = "log2 fold change (High / Low)", y = "-log10(FDR)", colour = NULL) +
  theme_hdac()
save_plot(p, OUT, "03A_volcano_noHDAC10", 8.5, 7)
logfun("volcano without HDAC10 written: 03A_volcano_noHDAC10")


p <- ggplot(res_df, aes(x = log10(baseMean + 1), y = log2FoldChange, colour = direction)) +
  geom_point(size = 0.7, alpha = 0.7, na.rm = TRUE) +
  scale_colour_manual(values = c(Up = COL_HIGH, Down = COL_LOW, NS = "grey75"),
                      labels = c(Up = "Up in High", Down = "Down in High", NS = "Not significant")) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_hline(yintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed", colour = "grey50") +
  labs(title = "MA plot: HDAC10 high vs low",
       x = "log10(mean normalised count + 1)", y = "log2 fold change", colour = NULL) +
  theme_hdac()
save_plot(p, OUT, "03B_MA_plot", 8.5, 6.5)


vsd <- vst(dds, blind = TRUE)
mat <- assay(vsd)

n_hm <- min(50, nrow(sig))
if (n_hm >= 2) {
  hm_genes <- sig$gene[seq_len(n_hm)]
  z <- t(scale(t(mat[hm_genes, , drop = FALSE])))
  z[z > 2] <- 2; z[z < -2] <- -2

  ann_col <- data.frame(group = si$group,
                        Patient = si$Patient,
                        `cells` = cut(si$n_cells, breaks = c(0, 10, 50, 200, 1000, Inf),
                                      labels = c("<10", "10-49", "50-199", "200-999", ">=1000")),
                        row.names = si$sample_id, check.names = FALSE)
  ann_col <- ann_col[colnames(mat), , drop = FALSE]


  ord <- order(si$Patient, si$group)
  z <- z[, ord]
  ann_col <- ann_col[ord, , drop = FALSE]

  grp_cols <- c(High = COL_HIGH, Low = COL_LOW)
  ann_colors <- list(
    group = grp_cols,
    cells = c("<10" = "#E64B35", "10-49" = "#F39B7F", "50-199" = "#4DBBD5",
              "200-999" = "#3C5488", ">=1000" = "#00A087"))

  for (fmt in c("pdf", "png")) {
    f <- file.path(OUT, paste0("03C_top_DEG_heatmap.", fmt))
    if (fmt == "pdf") pdf(f, width = 10, height = 9) else
      png(f, width = 10, height = 9, units = "in", res = 300)
    pheatmap(z, cluster_cols = FALSE, cluster_rows = TRUE,
             annotation_col = ann_col[, c("group", "cells"), drop = FALSE],
             annotation_colors = ann_colors,
             show_colnames = FALSE, fontsize_row = 6,
             color = grDevices::colorRampPalette(c("#4DBBD5", "white", "#E64B35"))(100),
             breaks = seq(-2, 2, length.out = 101),
             main = paste0("Top ", n_hm, " DEGs (vst, row z-score): High vs Low"))
    dev.off()
  }
  saveRDS(z, file.path(OUT, "03C_heatmap_zscore_topDEG.rds"))
} else {
  logfun("WARNING: 显著基因少于 2 个，跳过热图")
}

if (nrow(sig) > 0) {
  p <- ggplot(sig, aes(x = direction, y = log2FoldChange, fill = direction)) +
    geom_violin(trim = FALSE, alpha = 0.6) +
    geom_boxplot(width = 0.15, outlier.size = 0.3, fill = "white") +
    scale_fill_manual(values = c(Up = COL_HIGH, Down = COL_LOW)) +
    labs(title = "log2FC distribution of significant DEGs",
         x = NULL, y = "log2 fold change (High / Low)") +
    theme_hdac() + NoLegend()
  save_plot(p, OUT, "03D_DEG_log2FC_distribution", 6, 5.5)
}


if (nrow(sig) > 0) {
  logfun("NOTE: patient-level gene contributions are not computed (pseudobulk design)")
}


top20 <- head(res_df[, c("gene", "baseMean", "log2FoldChange", "lfcSE",
                         "stat", "pvalue", "padj", "direction")], 20)
write_table(top20, OUT, "03_top20_DEG_table")

logfun("files written to ", OUT)
logfun("DONE 03_DEG_pseudobulk.R")
