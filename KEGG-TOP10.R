
library("clusterProfiler")
library("org.Hs.eg.db")
library("enrichplot")
library("ggplot2")

rt=read.csv("03_DEG_significant-delete-MT-GENES.csv",header=T,check.names=F)   

rt$ENTREZid = mapIds(x = org.Hs.eg.db,
                     keys = rt$gene, 
                     keytype = "SYMBOL", 
                     column = "ENTREZID") 
rt=rt[is.na(rt[,"ENTREZid"])==F,]                             
gene=rt$ENTREZid
R.utils::setOption("clusterProfiler.download.method",'auto')
kk <- enrichKEGG(gene = gene,
                 organism = 'hsa',
                 pvalueCutoff = 0.05,
                 qvalueCutoff =0.05)
head(kk)[,1:6]

kk_dt <- as.data.frame(kk)
dim(kk_dt)
write.csv(kk_dt,file = "kegg-results-delete-MT-GENES.csv",row.names = T)


library(ggplot2)

kegg <- read.csv(file="kegg-results-delete-MT-GENES.csv", stringsAsFactors = FALSE)
dat <- head(kegg, 10L)


dat$ratio <- vapply(
  strsplit(dat$GeneRatio, "/", fixed = TRUE),
  function(x) as.numeric(x[1]) / as.numeric(x[2]),
  numeric(1)
)
dat$log_p <- -log10(pmax(dat$p.adjust, .Machine$double.xmin))


dat <- dat[order(dat$ratio), , drop = FALSE]
dat$pathway <- factor(
  toupper(dat$Description),
  levels = toupper(dat$Description)
)

p <- ggplot(dat, aes(x = ratio, y = pathway)) +
  geom_point(
    aes(size = Count, fill = log_p),
    shape = 21, colour = "#303030", stroke = 1.05
  ) +
  scale_size_area(name = "Gene Count", max_size = 9) +
  scale_fill_viridis_c(
    name = expression(-log[10](italic(P) ~ value)),
    option = "D"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.10))) +
  scale_y_discrete(labels = scales::label_wrap(40)) +
  guides(
    size = guide_legend(order = 1, override.aes = list(fill = "white")),
    fill = guide_colourbar(order = 2)
  ) +
  labs(title = "KEGG Enrichment", x = "GeneRatio", y = NULL) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5),
    panel.border = element_rect(colour = "#808080", fill = NA, linewidth = 0.9),
    panel.grid.major = element_line(colour = "#CCCCCC", linewidth = 0.6),
    panel.grid.minor = element_blank(),
    axis.text = element_text(colour = "black"),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text(colour = "#008A30"),
    legend.title = element_text(colour = "#52399E"),
    legend.text = element_text(colour = "#C33D30"),
    legend.position = "right"
  )

ggsave(
  filename = "KEGG_top10-DELETE-MT-GENES.pdf",
  plot = p,
  device = "pdf",
  width = 9,
  height = 6,
  units = "in"
)



