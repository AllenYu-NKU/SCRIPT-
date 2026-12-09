

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(Matrix)
})

source(file.path("/mnt/d/实验/HDAC10_single_cell_GSE135337/5.富集分析/new",
                 "utils_HDAC10.R"))


MIN_CELLS_PER_GROUP <- 10     
DROP_SMALL_GROUPS   <- FALSE  

OUT <- file.path(OUT_ROOT, "02_pseudobulk")
logfun <- open_logger(file.path(OUT_ROOT, "logs", "02_pseudobulk.log"))
on.exit(close_logger(logfun), add = TRUE)

logfun("=====================================================================")
logfun("02_pseudobulk.R  start")
logfun("MIN_CELLS_PER_GROUP = ", MIN_CELLS_PER_GROUP,
       "; DROP_SMALL_GROUPS = ", DROP_SMALL_GROUPS)
logfun("=====================================================================")


t0 <- Sys.time()
scRNA <- readRDS(INPUT_RDS)
logfun(sprintf("loaded object: %d x %d (%.1f min)", nrow(scRNA), ncol(scRNA),
               as.numeric(difftime(Sys.time(), t0, units = "mins"))))

md <- scRNA@meta.data
stopifnot(all(c("Patient", "tissue", "seurat_clusters") %in% colnames(md)))

expr_raw <- LayerData(scRNA[["RNA"]], layer = "data")["HDAC10", ]
expr <- stats::setNames(as.numeric(expr_raw), colnames(scRNA))

GROUP_START_PROP <- 0.05
GROUP_UNIT_LABEL <- "All cells (global)"
md$group_unit <- GROUP_UNIT_LABEL
grp <- compute_hdac10_grouping(expr, md$group_unit,
                               start_prop = GROUP_START_PROP, min_prop = 0.001)
logfun("grouping scope: ALL cells (global), start_prop = ", GROUP_START_PROP)
for (w in grp$warnings) logfun("WARNING: ", w)

stopifnot(identical(grp$labels$cell, colnames(scRNA)))
md$cell <- colnames(scRNA)
md$HDAC10_group <- grp$labels$group
md$HDAC10_expr  <- expr
scRNA@meta.data <- md

tumor_cells <- colnames(scRNA)[!is.na(scRNA$Patient)]
logfun(sprintf("tumor cells: %d / %d; normal cells excluded: %d",
               length(tumor_cells), ncol(scRNA), sum(is.na(scRNA$Patient))))

md_t <- md[tumor_cells, ]
if (any(is.na(md_t$HDAC10_group))) {
  logfun("ERROR: 存在未成功分组的肿瘤细胞: ",
         paste(unique(md_t$Patient[is.na(md_t$HDAC10_group)]), collapse = ", "))
  stop("分组后某组为空/无法分组，停止（按任务要求）")
}

tab <- table(md_t$Patient, md_t$HDAC10_group)
logfun("cells per Patient x group:")
logfun(paste(capture.output(print(tab)), collapse = " | "))

if (any(tab == 0)) {
  bad <- rownames(tab)[rowSums(tab == 0) > 0]
  logfun("ERROR: 以下患者缺少某一分组: ", paste(bad, collapse = ", "))
  stop("分组后某组为空，停止（按任务要求）")
}

scRNA$pb_group <- ifelse(!is.na(scRNA$Patient),
                         paste(scRNA$Patient, scRNA$HDAC10_group, sep = "__"),
                         "DROP")

t0 <- Sys.time()
pb_list <- AggregateExpression(
  scRNA, assays = "RNA", features = rownames(scRNA),
  group.by = "pb_group", return.seurat = FALSE
)
pb <- pb_list[["RNA"]]
pb <- pb[, colnames(pb) != "DROP", drop = FALSE]
logfun(sprintf("AggregateExpression done: %d genes x %d samples (%.1f min)",
               nrow(pb), ncol(pb),
               as.numeric(difftime(Sys.time(), t0, units = "mins"))))


col_raw <- colnames(pb)
sample_info <- data.frame(
  raw_id  = col_raw,
  Patient = sub("-+(High|Low)$", "", col_raw),
  group   = sub("^.*-+(High|Low)$", "\\1", col_raw),
  stringsAsFactors = FALSE
)
if (!all(sample_info$group %in% c("High", "Low"))) {
  logfun("DEBUG colnames: ", paste(head(col_raw, 10), collapse = " | "))
  logfun("DEBUG groups: ", paste(unique(sample_info$group), collapse = " | "))
  stop("无法解析分组标签")
}
if (!all(sample_info$Patient %in% unique(na.omit(md$Patient)))) {
  logfun("DEBUG colnames: ", paste(head(col_raw, 10), collapse = " | "))
  logfun("DEBUG parsed patients: ", paste(head(unique(sample_info$Patient), 10), collapse = " | "))
  logfun("DEBUG object patients: ", paste(head(unique(na.omit(md$Patient)), 10), collapse = " | "))
  stop("伪批量样本患者名与原对象不一致")
}
sample_info$sample_id <- paste(sample_info$Patient, sample_info$group, sep = "_")
sample_info <- sample_info[order(sample_info$Patient, sample_info$group), ]
pb <- pb[, sample_info$raw_id, drop = FALSE]
colnames(pb) <- sample_info$sample_id

logfun("sample ids: ", paste(head(sample_info$sample_id, 4), collapse = ", "), ", ...")
logfun(sprintf("total counts check: pb total = %.0f; sum of tumor cell counts = %.0f",
               sum(pb), sum(md_t$nCount_RNA)))


cell_stats <- md_t %>%
  group_by(Patient, HDAC10_group) %>%
  summarise(n_cells = n(),
            n_hdac10_pos_cells = sum(HDAC10_expr > 0),
            mean_HDAC10_in_group = mean(HDAC10_expr),
            .groups = "drop") %>%
  rename(group = HDAC10_group)

grp_sum <- grp$summary
stopifnot(nrow(grp_sum) == 1)
glob_prop <- grp_sum$prop_final
glob_thr  <- grp_sum$threshold
logfun(sprintf("global grouping: prop_final = %.4f, threshold = %.6f, status = %s",
               glob_prop, glob_thr, grp_sum$status))
sample_info <- sample_info %>%
  left_join(cell_stats, by = c("Patient", "group")) %>%
  mutate(
    grouping_scope  = "all cells (global)",
    global_prop     = glob_prop,
    global_threshold = glob_thr,
    total_counts = Matrix::colSums(pb)[sample_id],
    n_genes_detected = Matrix::colSums(pb > 0)[sample_id],
    mean_counts_per_cell = total_counts / n_cells,
    pct_hdac10_pos_cells = 100 * n_hdac10_pos_cells / n_cells,
    small_group = n_cells < MIN_CELLS_PER_GROUP,
    dropped = DROP_SMALL_GROUPS & small_group
  )

logfun("small groups (<", MIN_CELLS_PER_GROUP, " cells): ",
       paste(sprintf("%s_%s(n=%d)", sample_info$Patient[sample_info$small_group],
                     sample_info$group[sample_info$small_group],
                     sample_info$n_cells[sample_info$small_group]), collapse = ", "))

if (any(sample_info$dropped)) {
  keep <- !sample_info$dropped
  logfun("dropping ", sum(!keep), " small-group samples (DROP_SMALL_GROUPS=TRUE)")
  sample_info <- sample_info[keep, ]
  pb <- pb[, sample_info$sample_id, drop = FALSE]
} else if (any(sample_info$small_group)) {
  logfun("small groups are RETAINED and flagged in sample_info (small_group=TRUE)")
}

sample_info$raw_id <- NULL


saveRDS(pb, file.path(OUT, "02_pseudobulk_counts.rds"))
utils::write.csv(as.matrix(pb), file.path(OUT, "02_pseudobulk_counts.csv"))
saveRDS(sample_info, file.path(OUT, "02_pseudobulk_sample_info.rds"))
write_table(sample_info, OUT, "02_pseudobulk_sample_info")
write_table(sample_info, OUT, "02_pseudobulk_sample_info", tsv = TRUE)

saveRDS(md_t[, c("cell", "Patient", "tissue", "seurat_clusters",
                 "HDAC10_expr", "HDAC10_group")],
        file.path(OUT, "02_tumor_cell_group_assignment.rds"))
utils::write.csv(md_t[, c("cell", "Patient", "tissue", "seurat_clusters",
                          "HDAC10_expr", "HDAC10_group")],
                 gzfile(file.path(OUT, "02_tumor_cell_group_assignment.csv.gz")),
                 row.names = FALSE)


pb_obj <- CreateSeuratObject(counts = pb, project = "HDAC10_pseudobulk",
                             min.cells = 0, min.features = 0)
pb_obj$Patient <- sample_info$Patient[match(colnames(pb_obj), sample_info$sample_id)]
pb_obj$group   <- factor(sample_info$group[match(colnames(pb_obj), sample_info$sample_id)],
                         levels = c("Low", "High"))
pb_obj$n_cells <- sample_info$n_cells[match(colnames(pb_obj), sample_info$sample_id)]
pb_obj$small_group <- sample_info$small_group[match(colnames(pb_obj), sample_info$sample_id)]
pb_obj <- NormalizeData(pb_obj, verbose = FALSE)
saveRDS(pb_obj, file.path(OUT, "02_pseudobulk_seurat.rds"))

logfun("pseudobulk matrix: ", nrow(pb), " genes x ", ncol(pb), " samples")
logfun("samples per group: ",
       paste(names(table(sample_info$group)), table(sample_info$group), sep = "=", collapse = ", "))


si <- sample_info
si$sample_label <- paste0(si$Patient, " (", si$group, ")")
si$sample_label <- factor(si$sample_label, levels = si$sample_label[order(si$Patient, si$group)])

p <- ggplot(si, aes(x = sample_label, y = n_cells, fill = group)) +
  geom_col(width = 0.75) +
  geom_hline(yintercept = MIN_CELLS_PER_GROUP, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c(High = COL_HIGH, Low = COL_LOW)) +
  coord_flip() +
  labs(title = "Cells contributing to each pseudobulk sample",
       subtitle = paste0("Dashed line = ", MIN_CELLS_PER_GROUP,
                         " cells; samples below are flagged, not dropped"),
       x = NULL, y = "Number of cells", fill = "HDAC10 group") +
  theme_hdac()
save_plot(p, OUT, "02A_cells_per_pseudobulk_sample", 8, 7)

p <- ggplot(si, aes(x = sample_label, y = total_counts / 1e6, fill = group)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c(High = COL_HIGH, Low = COL_LOW)) +
  coord_flip() +
  labs(title = "Library size of pseudobulk samples",
       x = NULL, y = "Total counts (millions)", fill = "HDAC10 group") +
  theme_hdac()
save_plot(p, OUT, "02B_library_size_per_sample", 8, 7)


cpm <- log2(t(t(as.matrix(pb)) / colSums(as.matrix(pb)) * 1e6) + 1)
top_var <- order(apply(cpm, 1, var), decreasing = TRUE)[1:2000]
pca <- prcomp(t(cpm[top_var, ]), scale. = TRUE)
pca_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                     Patient = si$Patient, group = si$group,
                     n_cells = si$n_cells, small = si$small_group)
pv <- round(100 * summary(pca)$importance[2, 1:2], 1)
p <- ggplot(pca_df, aes(PC1, PC2, colour = group, shape = small)) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = Patient), size = 2.4, max.overlaps = 30,
                           show.legend = FALSE) +
  scale_colour_manual(values = c(High = COL_HIGH, Low = COL_LOW)) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17),
                     labels = c(">=10 cells", "<10 cells")) +
  labs(title = "PCA of pseudobulk samples (log2 CPM, top 2000 variable genes)",
       x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"),
       colour = "HDAC10 group", shape = "Group size") +
  theme_hdac()
save_plot(p, OUT, "02C_pca_pseudobulk_samples", 8, 6.5)


ord <- order(si$Patient, si$group)
cor_mat <- cor(cpm[top_var, ord], method = "pearson")
ann <- data.frame(group = si$group[ord], Patient = si$Patient[ord],
                  row.names = si$sample_id[ord])
pdf(file.path(OUT, "02D_sample_correlation_heatmap.pdf"), width = 10, height = 9)
pheatmap::pheatmap(cor_mat, annotation_col = ann, annotation_row = ann,
                   show_colnames = FALSE, show_rownames = FALSE,
                   main = "Pearson correlation of pseudobulk samples (top 2000 variable genes)",
                   color = grDevices::colorRampPalette(c("white", "#F39B7F", "#E64B35"))(100))
dev.off()
png(file.path(OUT, "02D_sample_correlation_heatmap.png"), width = 10, height = 9,
    units = "in", res = 300)
pheatmap::pheatmap(cor_mat, annotation_col = ann, annotation_row = ann,
                   show_colnames = FALSE, show_rownames = FALSE,
                   main = "Pearson correlation of pseudobulk samples (top 2000 variable genes)",
                   color = grDevices::colorRampPalette(c("white", "#F39B7F", "#E64B35"))(100))
dev.off()

logfun("figures written to ", OUT)
logfun("DONE 02_pseudobulk.R")
