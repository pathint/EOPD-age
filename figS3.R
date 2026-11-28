# ============================================================
# figS3_new.R — Supplementary Fig. S3: scRNA-seq UMAP overview
#
#   (a) All cell types (UMAP)
#   (b) CD8 T-cell subsets (DBSCAN-filtered embeddings)
#   (c) CD8 T-cell groups (DBSCAN-filtered)
#   (d) Group-wise UMAP densities (DBSCAN-filtered)
#
# Data: data/processed/scRNA/scRNA_PD.rds (Seurat)
# DBSCAN filter follows scRNA/plot_CD8mod2.R (eps = 1.5, minPts = 30,
# largest non-noise cluster retained).
# Style follows age/fig5_new.R (theme_minimal base_size = 8).
#
# Run from: /Users/xwang/Documents/res/pd/ep/workspace
# Output:
#   mimoclaw_workspace/age/out/figs/si/FigS3_umap_density.pdf
#   mimoclaw_workspace/age/out/taco/figS3_new_stats.txt
# ============================================================

setwd("~/Documents/res/pd/ep/workspace")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dbscan)
  library(data.table)
})

dir.create("mimoclaw_workspace/age/out/figs/si",
           recursive = TRUE, showWarnings = FALSE)

dat <- readRDS("data/processed/scRNA/scRNA_PD.rds")

dat$group <- factor(
  ifelse(as.character(dat$group3) %in% c("Advance_PD", "Early_PD"),
         "LOPD", as.character(dat$group3)),
  levels = c("HC", "LOPD", "EOPD_Untreated", "EOPD_Treated"))

umap_all <- as.data.table(Embeddings(dat, "umap"))
setnames(umap_all, c("UMAP1", "UMAP2"))
umap_all[, cell_type := as.character(dat$predicted.celltype.l2)]
umap_all[, group := dat$group]

# ---- CD8 subsets + DBSCAN filter (plot_CD8mod2.R caliber) ----
cd8_types <- c("CD8 TEM", "CD8 Naive", "CD8 TCM", "CD8 Proliferating")
keep <- as.character(dat$predicted.celltype.l2) %in% cd8_types
cd8 <- dat[, keep]
um <- as.data.table(Embeddings(cd8, "umap"))
setnames(um, c("UMAP1", "UMAP2"))
um[, subset := factor(as.character(cd8$predicted.celltype.l2), levels = cd8_types)]
um[, group := cd8$group]

db <- dbscan(as.matrix(um[, .(UMAP1, UMAP2)]), eps = 1.5, minPts = 30)
um[, db_cluster := db$cluster]
main_lab <- names(sort(table(um[db_cluster != 0]$db_cluster), decreasing = TRUE))[1]
umc <- um[db_cluster == as.integer(main_lab)]
umc[, subset := factor(subset, levels = cd8_types)]

ct8_colors <- c(
  "CD8 Naive" = "#66C2A5", "CD8 TCM" = "#FC8D62",
  "CD8 TEM" = "#8DA0CB", "CD8 Proliferating" = "#E78AC3")
grp_col <- c(
  "HC" = "#A0A0A0", "LOPD" = "#F39C12",
  "EOPD_Untreated" = "#E74C3C", "EOPD_Treated" = "#F1948A")

theme_pub <- theme_minimal(base_size = 8) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
    axis.ticks = element_line(color = "black", linewidth = 0.3),
    axis.text = element_text(color = "black", size = 7),
    axis.title = element_text(color = "black", size = 8),
    plot.title = element_text(size = 8, face = "bold"),
    legend.key.size = unit(0.35, "cm"),
    legend.text = element_text(size = 6.5),
    legend.title = element_text(size = 7, face = "bold"),
    strip.text = element_text(size = 7),
    plot.margin = margin(4, 4, 4, 4, "pt")
  )

umap_theme <- theme_pub + theme(
  axis.text = element_blank(), axis.ticks = element_blank(),
  panel.grid = element_blank())

p_a <- ggplot(umap_all[sample(.N)], aes(UMAP1, UMAP2, color = cell_type)) +
  geom_point(size = 0.18, alpha = 0.6) +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Cell type",
       title = "A. All cell types") +
  umap_theme +
  guides(color = guide_legend(override.aes = list(size = 1.6, alpha = 1)))

p_b <- ggplot(umc[sample(.N)], aes(UMAP1, UMAP2, color = subset)) +
  geom_point(size = 0.25, alpha = 0.6) +
  scale_color_manual(values = ct8_colors) +
  labs(x = "UMAP 1", y = "UMAP 2", color = "CD8 subset",
       title = "B. CD8+ T subsets") +
  umap_theme +
  guides(color = guide_legend(override.aes = list(size = 1.6, alpha = 1)))

p_c <- ggplot(umc[sample(.N)], aes(UMAP1, UMAP2, color = group)) +
  geom_point(size = 0.25, alpha = 0.6) +
  scale_color_manual(values = grp_col) +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Group",
       title = "C. CD8+ T cells by group") +
  umap_theme +
  guides(color = guide_legend(override.aes = list(size = 1.6, alpha = 1)))

p_d <- ggplot(umc, aes(UMAP1, UMAP2)) +
  geom_point(size = 0.15, color = "grey88") +
  stat_density_2d(aes(color = after_stat(level)), bins = 8, linewidth = 0.35,
                  show.legend = FALSE) +
  scale_color_gradient(low = "#FDE0DD", high = "#E74C3C") +
  facet_wrap(~ group, ncol = 2) +
  labs(x = "UMAP 1", y = "UMAP 2",
       title = "D. Group-wise density") +
  umap_theme +
  theme(strip.text = element_text(size = 7, face = "bold"))

fig <- (p_a | p_b) / (p_c | p_d) + plot_layout(heights = c(1, 1))
ggsave("mimoclaw_workspace/age/out/figs/si/FigS3_umap_density.pdf", fig,
       width = 7.08, height = 5.6, device = cairo_pdf)

stats_lines <- c(
  "=== FigS3 stats: scRNA UMAP overview ===",
  sprintf("all cells: %d; annotated cell types: %d",
          nrow(umap_all), uniqueN(umap_all$cell_type)),
  sprintf("CD8 cells: %d; after DBSCAN (eps=1.5, minPts=30, main cluster): %d",
          nrow(um), nrow(umc)),
  "",
  "CD8 subset counts:",
  paste(capture.output(print(umc[, .N, by = subset][order(subset)])), collapse = "\n"),
  "",
  "CD8 group counts:",
  paste(capture.output(print(umc[, .N, by = group][order(group)])), collapse = "\n"),
  "",
  "Per-group within-CD8 naive fractions are reported in Supplementary Table S10.")
writeLines(stats_lines, "mimoclaw_workspace/age/out/taco/figS3_new_stats.txt")
cat(paste(stats_lines, collapse = "\n"), "\n>>> DONE\n")
