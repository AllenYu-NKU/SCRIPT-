
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(scales)
  library(RColorBrewer)
  library(patchwork)
})

source(file.path("/mnt/d/实验/HDAC10_single_cell_GSE135337/5.富集分析/new",
                 "utils_HDAC10.R"))

OUT <- file.path(OUT_ROOT, "01_composition")
logfun <- open_logger(file.path(OUT_ROOT, "logs", "01_composition.log"))
on.exit(close_logger(logfun), add = TRUE)

logfun("=====================================================================")
logfun("01_composition_HDAC10.R  start")
logfun("R: ", R.version.string)
logfun("input: ", INPUT_RDS)
logfun("=====================================================================")


t0 <- Sys.time()
scRNA <- readRDS(INPUT_RDS)
logfun(sprintf("loaded object: %d genes x %d cells (%.1f min)",
               nrow(scRNA), ncol(scRNA),
               as.numeric(difftime(Sys.time(), t0, units = "mins"))))

req <- c("seurat_clusters", "Patient", "tissue")
stopifnot(all(req %in% colnames(scRNA@meta.data)))
stopifnot("HDAC10" %in% rownames(scRNA))

md <- scRNA@meta.data
expr_raw <- LayerData(scRNA[["RNA"]], layer = "data")["HDAC10", ]
expr <- stats::setNames(as.numeric(expr_raw), colnames(scRNA))
md$HDAC10_expr <- expr
md$cell <- colnames(scRNA)

logfun(sprintf("HDAC10: nonzero %d/%d (%.2f%%), mean=%.4f, median=%.4f",
               sum(expr > 0), length(expr), 100 * mean(expr > 0),
               mean(expr), median(expr)))
logfun("cluster levels: ", paste(levels(md$seurat_clusters), collapse = ", "))
logfun("tissue: ", paste(names(table(md$tissue)), table(md$tissue), sep = "=", collapse = ", "))
logfun(sprintf("Patient: %d tumor patients (%d cells); %d cells with Patient=NA (Normal)",
               length(unique(na.omit(md$Patient))), sum(!is.na(md$Patient)),
               sum(is.na(md$Patient))))

GROUP_START_PROP <- 0.05   
GROUP_UNIT_LABEL <- "All cells (global)"

md$group_unit <- GROUP_UNIT_LABEL
md$unit_type  <- "All_cells"
md$display_unit <- ifelse(!is.na(md$Patient), md$Patient,
                          paste0("Normal_", md$orig.ident))

logfun("grouping scope: ALL cells (global), start_prop = ", GROUP_START_PROP,
       " (", ncol(scRNA), " cells from ", length(unique(na.omit(md$Patient))),
       " tumor patients + ", length(unique(md$orig.ident[is.na(md$Patient)])),
       " normal samples)")

grp <- compute_hdac10_grouping(expr = expr, unit = md$group_unit,
                               start_prop = GROUP_START_PROP, min_prop = 0.001)

for (w in grp$warnings) logfun("WARNING: ", w)


stopifnot(identical(grp$labels$cell, colnames(scRNA)))
md$HDAC10_group <- grp$labels$group  
stopifnot(identical(as.character(grp$labels$cell), colnames(scRNA)))
md$group_threshold  <- grp$summary$threshold[grp$summary$unit == GROUP_UNIT_LABEL]
md$group_prop_final <- grp$summary$prop_final[grp$summary$unit == GROUP_UNIT_LABEL]

md$HDAC10_group_plot <- factor(md$HDAC10_group, levels = c("High", "Low"))
scRNA@meta.data <- md

logfun(sprintf("global threshold (>= q%.1f): %.6f", 100 * (1 - GROUP_START_PROP),
               unique(md$group_threshold)))
logfun("group counts (all cells): ",
       paste(capture.output(table(md$HDAC10_group_plot, useNA = "ifany")), collapse = "; "))
logfun("group counts (tumor only): ",
       paste(capture.output(table(md$HDAC10_group[md$tissue == "Tumor"], useNA = "ifany")),
             collapse = "; "))
logfun("group counts (normal only): ",
       paste(capture.output(table(md$HDAC10_group[md$tissue == "Normal"], useNA = "ifany")),
             collapse = "; "))
logfun("per-patient tumor High cells: min=",
       min(tapply(md$HDAC10_group[md$tissue == "Tumor"] == "High",
                  md$Patient[md$tissue == "Tumor"], sum)),
       ", max=",
       max(tapply(md$HDAC10_group[md$tissue == "Tumor"] == "High",
                  md$Patient[md$tissue == "Tumor"], sum)))


md$Patient_lab <- ifelse(is.na(md$Patient), "Normal(NA)", md$Patient)
tab_cp <- as.data.frame.matrix(table(md$seurat_clusters, md$Patient_lab))
tab_cp <- tibble::rownames_to_column(tab_cp, "seurat_clusters")
tab_cp$Total <- rowSums(tab_cp[, -1, drop = FALSE])
write_table(tab_cp, OUT, "01_cluster_patient_cell_counts")

mat_cp <- as.matrix(tab_cp[, setdiff(colnames(tab_cp), c("seurat_clusters", "Total"))])
prop_cp <- prop.table(mat_cp, margin = 1) * 100
prop_cp <- data.frame(seurat_clusters = tab_cp$seurat_clusters,
                      as.data.frame(prop_cp), check.names = FALSE)
write_table(prop_cp, OUT, "01_cluster_patient_proportions_pct")


tab_ct <- as.data.frame.matrix(table(md$seurat_clusters, md$tissue))
tab_ct <- tibble::rownames_to_column(tab_ct, "seurat_clusters")
tab_ct$Total <- rowSums(tab_ct[, -1, drop = FALSE])
write_table(tab_ct, OUT, "01_cluster_tissue_cell_counts")
prop_ct <- prop.table(as.matrix(tab_ct[, c("Normal", "Tumor")]), margin = 1) * 100
prop_ct <- data.frame(seurat_clusters = tab_ct$seurat_clusters,
                      as.data.frame(prop_ct), check.names = FALSE)
write_table(prop_ct, OUT, "01_cluster_tissue_proportions_pct")

tab_cg <- as.data.frame.matrix(table(md$seurat_clusters, md$HDAC10_group_plot))
tab_cg <- tibble::rownames_to_column(tab_cg, "seurat_clusters")
tab_cg$Total <- rowSums(tab_cg[, -1, drop = FALSE])
write_table(tab_cg, OUT, "01_cluster_HDAC10_group_cell_counts")


summ_cl <- md %>%
  group_by(seurat_clusters) %>%
  summarise(
    n_cells           = n(),
    n_tumor           = sum(tissue == "Tumor"),
    n_normal          = sum(tissue == "Normal"),
    HDAC10_mean       = mean(HDAC10_expr),
    HDAC10_median     = median(HDAC10_expr),
    HDAC10_max        = max(HDAC10_expr),
    n_HDAC10_pos      = sum(HDAC10_expr > 0),
    pct_HDAC10_pos    = 100 * mean(HDAC10_expr > 0),
    HDAC10_mean_pos   = ifelse(sum(HDAC10_expr > 0) > 0,
                               mean(HDAC10_expr[HDAC10_expr > 0]), 0),
    n_high            = sum(HDAC10_group == "High", na.rm = TRUE),
    n_low             = sum(HDAC10_group == "Low", na.rm = TRUE),
    pct_high          = 100 * sum(HDAC10_group == "High", na.rm = TRUE) / n(),
    n_high_tumor      = sum(HDAC10_group == "High" & tissue == "Tumor", na.rm = TRUE),
    n_low_tumor       = sum(HDAC10_group == "Low" & tissue == "Tumor", na.rm = TRUE),
    .groups = "drop") %>%
  arrange(seurat_clusters)
write_table(as.data.frame(summ_cl), OUT, "01_cluster_HDAC10_summary")

grp_sum <- grp$summary
grp_sum$scope <- "all cells (tumor + normal, global)"
grp_sum <- grp_sum[, c("unit", "scope", "n_cells", "n_hdac10_pos",
                       "pct_hdac10_pos", "prop_start", "prop_final",
                       "threshold", "n_high", "n_low", "pct_high",
                       "n_attempts", "zero_in_high_final", "status")]
write_table(grp_sum, OUT, "01_HDAC10_grouping_summary")
write_table(grp_sum, OUT, "01_HDAC10_grouping_summary", tsv = TRUE)
logfun("grouping summary written: 01_HDAC10_grouping_summary.csv/.tsv")

iter <- grp$iterations
iter$unit_type <- md$unit_type[match(iter$unit, md$group_unit)]
write_table(iter[, c("unit", "unit_type", "n_cells", "attempt", "prop",
                     "threshold", "n_high", "zero_in_high")],
            OUT, "01_HDAC10_grouping_iterations")


g_by_pat <- md %>%
  filter(!is.na(Patient), !is.na(HDAC10_group)) %>%
  count(Patient, HDAC10_group, name = "n_cells") %>%
  group_by(Patient) %>%
  mutate(pct = 100 * n_cells / sum(n_cells)) %>%
  ungroup()
write_table(as.data.frame(g_by_pat), OUT, "01_group_by_patient")

g_by_tis <- md %>%
  count(tissue, HDAC10_group_plot, name = "n_cells") %>%
  group_by(tissue) %>%
  mutate(pct = 100 * n_cells / sum(n_cells)) %>%
  ungroup()
write_table(as.data.frame(g_by_tis), OUT, "01_group_by_tissue")

g_by_cl <- md %>%
  count(seurat_clusters, HDAC10_group_plot, name = "n_cells") %>%
  group_by(seurat_clusters) %>%
  mutate(pct = 100 * n_cells / sum(n_cells)) %>%
  ungroup()
write_table(as.data.frame(g_by_cl), OUT, "01_group_by_cluster")


cell_meta <- md[, c("cell", "orig.ident", "batch", "Patient", "tissue",
                    "seurat_clusters", "subtype", "HDAC10_expr",
                    "display_unit", "group_unit", "unit_type", "HDAC10_group",
                    "HDAC10_group_plot", "group_prop_final", "group_threshold")]
saveRDS(cell_meta, file.path(OUT, "01_cell_metadata_with_HDAC10_group.rds"))
logfun("cell metadata rds written: 01_cell_metadata_with_HDAC10_group.rds")


pal_group <- c("High" = COL_HIGH, "Low" = COL_LOW)
patient_levels <- sort(unique(na.omit(md$Patient)))
pal_patient <- setNames(grDevices::hcl.colors(length(patient_levels),
                                              palette = "Dark 3"),
                        patient_levels)


cp_long <- md %>% count(seurat_clusters, Patient_lab, name = "n") %>%
  group_by(seurat_clusters) %>%
  mutate(pct = 100 * n / sum(n)) %>% ungroup()

p <- ggplot(cp_long, aes(x = seurat_clusters, y = pct, fill = Patient_lab)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = c(pal_patient, "Normal(NA)" = "grey80")) +
  labs(title = "Patient composition across epithelial clusters",
       subtitle = "Proportion of cells per cluster; grey = Normal cells (Patient NA)",
       x = "seurat_clusters", y = "Percentage of cells (%)", fill = "Patient") +
  theme_hdac() +
  theme(axis.text.x = element_text(angle = 0))
save_plot(p, OUT, "01A_cluster_patient_stacked", 12, 6.5)


ct_long <- md %>% count(seurat_clusters, tissue, name = "n") %>%
  group_by(seurat_clusters) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
p <- ggplot(ct_long, aes(x = seurat_clusters, y = pct, fill = tissue)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = c(Tumor = COL_TUMOR, Normal = COL_NORMAL)) +
  labs(title = "Tissue composition across epithelial clusters",
       x = "seurat_clusters", y = "Percentage of cells (%)", fill = "Tissue") +
  theme_hdac()
save_plot(p, OUT, "01B_cluster_tissue_stacked", 9, 6)


cg_long <- g_by_cl
p <- ggplot(cg_long, aes(x = seurat_clusters, y = pct, fill = HDAC10_group_plot)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = pal_group) +
  labs(title = "HDAC10 high/low expression groups across clusters",
       subtitle = "High/Low defined globally: HDAC10 >= 95th percentile of all cells (top 5%)",
       x = "seurat_clusters", y = "Percentage of cells (%)", fill = "HDAC10 group") +
  theme_hdac()
save_plot(p, OUT, "01C_cluster_HDAC10_group_stacked", 10, 6.5)


p <- FeaturePlot(scRNA, features = "HDAC10", reduction = "umap",
                 pt.size = 0.1, order = TRUE) +
  scale_colour_gradientn(colours = c("grey85", "#FFD966", "#F4A259", "#E64B35"),
                         name = "HDAC10\n(log-normalised)") +
  labs(title = "HDAC10 expression on UMAP") + theme_hdac()
save_plot(p, OUT, "01D_umap_HDAC10_expression", 8, 7)


p <- DimPlot(scRNA, group.by = "HDAC10_group_plot", reduction = "umap",
             pt.size = 0.1, cols = pal_group, order = c("High", "Low")) +
  labs(title = "HDAC10 high/low groups on UMAP",
       subtitle = sprintf("Global top 5%% threshold = %.3f (all %d cells)",
                          unique(md$group_threshold), nrow(md))) +
  theme_hdac() + guides(colour = guide_legend(override.aes = list(size = 3)))
save_plot(p, OUT, "01E_umap_HDAC10_group", 9.5, 7)


p <- DimPlot(scRNA, group.by = "tissue", split.by = "tissue", reduction = "umap",
             pt.size = 0.1, cols = c(Tumor = COL_TUMOR, Normal = COL_NORMAL)) +
  theme_hdac() + NoLegend() +
  labs(title = "UMAP split by tissue")
save_plot(p, OUT, "01F_umap_split_tissue", 11, 5.5)


p <- VlnPlot(scRNA, features = "HDAC10", group.by = "seurat_clusters",
             pt.size = 0, cols = grDevices::hcl.colors(17, "Dark 3")) +
  labs(title = "HDAC10 expression by cluster", x = "seurat_clusters", y = "HDAC10 expression") +
  theme_hdac() + NoLegend()
save_plot(p, OUT, "01G_violin_HDAC10_cluster", 11, 5.5)

p <- DotPlot(scRNA, features = "HDAC10", group.by = "seurat_clusters") +
  RotatedAxis() +
  labs(title = "HDAC10 expression dot plot by cluster") +
  theme_hdac()
save_plot(p, OUT, "01H_dotplot_HDAC10_cluster", 11, 5)


d1 <- summ_cl %>% select(seurat_clusters, HDAC10_mean, pct_HDAC10_pos) %>%
  pivot_longer(-seurat_clusters, names_to = "metric", values_to = "value")
p <- ggplot(d1, aes(x = seurat_clusters, y = value, fill = metric)) +
  geom_col(position = "dodge", width = 0.75) +
  facet_wrap(~metric, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c(HDAC10_mean = "#E64B35", pct_HDAC10_pos = "#4DBBD5")) +
  labs(title = "HDAC10 expression summary per cluster",
       x = "seurat_clusters", y = "Value") +
  theme_hdac() + NoLegend()
save_plot(p, OUT, "01I_cluster_HDAC10_mean_positive_rate", 9, 6.5)


p <- ggplot(g_by_pat, aes(x = Patient, y = pct, fill = HDAC10_group)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = c(High = COL_HIGH, Low = COL_LOW)) +
  coord_flip() +
  labs(title = "HDAC10 high/low group composition per tumor patient",
       subtitle = "Percentage of each patient's cells",
       x = "Patient", y = "Percentage of cells (%)", fill = "Group") +
  theme_hdac()
save_plot(p, OUT, "01J_group_by_patient", 8, 7.5)


p <- ggplot(g_by_tis, aes(x = tissue, y = n_cells, fill = HDAC10_group_plot)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = pal_group) +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", n_cells, pct)),
            position = position_stack(vjust = 0.5), size = 3, colour = "white") +
  labs(title = "HDAC10 high/low groups by tissue",
       subtitle = "Global top-5% grouping applied to tumor and normal cells alike",
       x = "Tissue", y = "Number of cells", fill = "HDAC10 group") +
  theme_hdac()
save_plot(p, OUT, "01K_group_by_tissue", 8, 6)


mosaic_file_pdf <- file.path(OUT, "01L_mosaic_cluster_tissue.pdf")
mosaic_file_png <- file.path(OUT, "01L_mosaic_cluster_tissue.png")
pdf(mosaic_file_pdf, width = 9, height = 6)
mosaicplot(table(md$seurat_clusters, md$tissue),
           color = c(COL_NORMAL, COL_TUMOR), main = "Mosaic: cluster x tissue",
           xlab = "seurat_clusters", ylab = "Tissue", las = 1, cex.axis = 0.9)
dev.off()
png(mosaic_file_png, width = 9, height = 6, units = "in", res = 300)
mosaicplot(table(md$seurat_clusters, md$tissue),
           color = c(COL_NORMAL, COL_TUMOR), main = "Mosaic: cluster x tissue",
           xlab = "seurat_clusters", ylab = "Tissue", las = 1, cex.axis = 0.9)
dev.off()


p <- ggplot(md, aes(x = reorder(display_unit, HDAC10_expr, FUN = mean),
                    y = HDAC10_expr, fill = tissue)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3) +
  scale_fill_manual(values = c(Tumor = COL_TUMOR, Normal = COL_NORMAL)) +
  coord_flip() +
  labs(title = "HDAC10 expression per patient / normal sample",
       subtitle = "Global grouping is not computed per patient; boxes are descriptive only",
       x = NULL, y = "HDAC10 expression", fill = "Tissue") +
  theme_hdac()
save_plot(p, OUT, "01M_HDAC10_expr_per_patient", 8, 8)


thr_val <- unique(md$group_threshold)
prop_val <- unique(md$group_prop_final)
n_high_all <- sum(md$HDAC10_group == "High")
n_low_all  <- sum(md$HDAC10_group == "Low")
p <- ggplot(md, aes(x = HDAC10_expr)) +
  stat_ecdf(geom = "step", linewidth = 0.8, colour = "#3C5488") +
  geom_vline(xintercept = thr_val, linetype = "dashed", colour = COL_HIGH) +
  geom_hline(yintercept = 1 - prop_val, linetype = "dotted", colour = COL_HIGH) +
  annotate("label", x = thr_val, y = 0.55, hjust = -0.05, size = 3.4,
           label = sprintf("threshold = %.3f\n(top %.2f%%)",
                           thr_val, 100 * prop_val),
           colour = COL_HIGH, fill = "white") +
  annotate("text", x = max(md$HDAC10_expr) * 0.98, y = 0.08, hjust = 1, size = 3.2,
           label = sprintf("High = %s cells (%.2f%%)\nLow = %s cells",
                           format(n_high_all, big.mark = ","), 100 * n_high_all / nrow(md),
                           format(n_low_all, big.mark = ","))) +
  coord_cartesian(xlim = c(0, 6)) +
  labs(title = "Global HDAC10 grouping threshold",
       subtitle = "ECDF over all 73,731 epithelial cells (tumor + normal)",
       x = "HDAC10 expression (log-normalised, clipped at 6)",
       y = "Cumulative fraction of cells") +
  theme_hdac()
save_plot(p, OUT, "01N_grouping_threshold_ecdf", 8, 6)

logfun("figures written to ", OUT)
logfun("DONE 01_composition_HDAC10.R")
