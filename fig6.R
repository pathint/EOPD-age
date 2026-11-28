# ============================================================
# Figure 6: Molecular programs and network view
# 6 面板组合:
#   (A) ME11 (tan) eigengene vs 残差 ΔAge          [数据列: RData ME12]
#   (B) ME14 (midnightblue) eigengene vs 残差 ΔAge  [数据列: RData ME15]
#   (C) turquoise 模块特征值分组箱线 
#   (D) turquoise vs SenMayo 衰老评分散点
#   (E) KEGG 富集气泡  
#   (F) PPI 网络 (预计算布局)
# 数据:
#   ../wgcna_results_v2/n8000_p5/wgcna.RData (MEs; v2 运行。编号: 项目 MEk =
#     RData 列 ME(k+1), grey=ME22; (A)(B) 取列 ME12/ME15 = tan/midnightblue
#     = 项目 ME11/ME14; ME12=salmon/ME15=lightcyan 为项目编号另两个模块)
#   out/taco/tAge_raw_results.rds (残差 delta)
#   ../scRNA/fig_data_combined.rds (df_ab/stat_sig/anno_text/kegg_top/lay_ppi)
# ME12/ME15 面板样式沿用 scRNA/plot_ME12_ME15_vs_tAge.R (per-facet x 裁剪);
# C-F 样式沿用 scRNA/02_plot_combined.R
# 输出: out/figs/publication/Fig6_programs_network.pdf
#       out/taco/fig6_stats.txt
# ============================================================


suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(data.table)
  library(dplyr)
  library(stringr)
  library(ggpubr)
  library(tidygraph)
  library(ggraph)
  library(ggforce)
})



dir.create("out/figs/publication", recursive = TRUE, showWarnings = FALSE)

# ============================================================
# (A)(B) ME12 / ME15 vs 残差 ΔAge
# ============================================================

load("../wgcna_results_v2/n8000_p5/wgcna.RData")   # MEs 

d <- as.data.table(readRDS("out/taco/tAge_raw_results.rds"))

hc_idx <- which(d$Group == "HC")
fit_hc <- lm(yugene_diff_EN_tAge ~ age_at_visit, data = d[hc_idx])
d[, delta := yugene_diff_EN_tAge - (coef(fit_hc)[1] + coef(fit_hc)[2] * age_at_visit)]
d[, PATNO := as.character(PATNO)]
d[, G := NA_character_]
d[Group == "PD" & AgeGroup == "EOPD", G := "EP"]
d[Group == "HC", G := "HC"]


me_df <- as.data.frame(MEs)
me_df$sample_id <- rownames(me_df)
me_df$PATNO    <- sub("PPMI_([0-9]+)_.+", "\\1", me_df$sample_id)
me_df$EVENT_ID <- sub("PPMI_[0-9]+_", "", me_df$sample_id)

fwrite(me_df, 
	   file.path("../wgcna_results_v2/n8000_p5/", "table3_module_eigengenes.csv"))

merged <- merge(as.data.table(me_df),
                d[, .(PATNO, EVENT_ID, G, delta, age_at_visit)],
                by = c("PATNO", "EVENT_ID"))

df <- merged[G %in% c("HC", "EP")]
df[, G := factor(G, levels = c("HC", "EP"), labels = c("HC", "EOPD"))]


# 项目编号 -> RData 数据列 (项目 MEk = RData 列 ME(k+1))
me_map <- c(ME11 = "ME12", ME14 = "ME15")   # tan, midnightblue
me_color <- c(ME11 = "tan", ME14 = "midnightblue")

stats <- rbindlist(lapply(names(me_map), function(m) {
  rbindlist(lapply(c("HC", "EOPD"), function(g) {
    sub <- df[G == g]
    ct <- suppressWarnings(cor.test(sub[[me_map[[m]]]], sub$delta,
                                    method = "spearman"))
    data.table(module = m, Group = g,
               rho = as.numeric(ct$estimate), p = ct$p.value)
  }))
}))

stats[, label := sprintf("rho == '%.2f' ~~ italic(P) == '%.1e'", rho, p)]
stats[, text_color := ifelse(Group == "HC", "black", "#E74C3C")]


grp_colors <- c("HC" = "#A0A0A0", "EOPD" = "#E74C3C")


theme_pub <- theme_minimal(base_size = 8) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        axis.ticks = element_line(color = "black", linewidth = 0.3),
        axis.ticks.length = unit(1.5, "pt"),
        axis.text = element_text(color = "black", size = 7),
        axis.title = element_text(color = "black", size = 8),
        legend.position = "none",
        strip.text = element_text(face = "bold", size = 8,
                                  margin = margin(2, 0, 2, 0, "pt")),
        strip.background = element_rect(fill = "grey92", color = NA),
        plot.margin = margin(4, 4, 4, 4, "pt"))



# per-facet x 裁剪 
df_me12 <- rbind(df[G == "HC"   & ME12 >= -0.10 & ME12 <= 0.10],
                 df[G == "EOPD" & ME12 >= -0.10 & ME12 <= 0.085])

df_me15 <- rbind(df[G == "HC"   & ME15 >= -0.08 & ME15 <= 0.10],
                 df[G == "EOPD" & ME15 >= -0.15 & ME15 <= 0.06])

make_panel <- function(data_col, mod_label, plot_data) {
  st <- stats[module == mod_label]
  st[, G := Group]
  ggplot(plot_data, aes(x = .data[[data_col]], y = delta, color = G)) +
    geom_point(size = 0.8, alpha = 0.5, shape = 16) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.6, alpha = 0.15) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25,
               color = "grey50") +
    geom_text(data = st[G == "HC"], aes(x = -Inf, y = Inf, label = label),
              hjust = -0.05, vjust = 1.5, size = 2.8, parse = TRUE,
              color = "black", show.legend = FALSE) +
    geom_text(data = st[G == "EOPD"], aes(x = -Inf, y = Inf, label = label),
              hjust = -0.05, vjust = 1.5, size = 2.8, parse = TRUE,
              color = "#E74C3C", show.legend = FALSE) +
    facet_wrap(~ G, ncol = 2, scales = "free_x") +
    scale_color_manual(values = grp_colors) +
    labs(x = paste0(mod_label, " eigengene (", me_color[[mod_label]], ")"),
         y = expression(Delta * "Age (yr)")) +
    theme_pub
}

p1 <- make_panel("ME12", "ME11", df_me12)
p2 <- make_panel("ME15", "ME14", df_me15)

# ============================================================
# (C)-(F) turquoise 模块 (fig_data_combined.rds; 02_plot_combined.R 样式)
# ============================================================

fig_data  <- readRDS("../scRNA/fig_data_combined.rds")

df_ab     <- fig_data$df_ab
stat_sig  <- fig_data$stat_sig
anno_text <- fig_data$anno_text
kegg_top  <- fig_data$kegg_top
lay_ppi   <- fig_data$lay_ppi

theme_pub2 <- function(base_size = 8, base_family = "Helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(axis.title = element_text(size = 8, color = "black"),
          axis.text = element_text(size = 7, color = "black"),
          axis.ticks = element_line(linewidth = 0.3),
          axis.line = element_line(linewidth = 0.4),
          legend.title = element_text(size = 7.5, face = "bold"),
          legend.text = element_text(size = 6.5),
          legend.key.size = unit(0.3, "cm"),
          legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(3, 3, 3, 3))
}


group_labels <- c("EC" = "EC", "LOPD" = "LOPD",
                  "EOPD_Untreated" = "EOPD\nUntreated",
                  "EOPD_Treated" = "EOPD\nTreated")

grp_colors2 <- c("EC" = "#A0A0A0", "LOPD" = "#F39C12",
                 "EOPD_Untreated" = "#F44336", "EOPD_Treated" = "#FF7043")

pathway_colors <- c("Parkinson disease" = "#E64B35E6",
                    "IgSF CAM signaling (A)" = "#4DBBD5E6",
                    "IgSF CAM signaling (B)" = "#00A087E6",
                    "Spliceosome" = "#3C5488E6",
                    "Antigen processing & presentation" = "#F39B7FE6",
                    "Oxidative phosphorylation" = "#8491B4E6",
                    "Other" = "#D9D9D980")


p_box <- ggplot(df_ab, aes(x = group, y = Turquoise, fill = group)) +
  geom_boxplot(outlier.size = 0.2, outlier.alpha = 0.3,
               width = 0.5, linewidth = 0.3) +
  {if (nrow(stat_sig) > 0)
    stat_pvalue_manual(stat_sig,
                       y.position = max(df_ab$Turquoise, na.rm = TRUE) * 1.05,
                       step.increase = 0.08, label = "p.signif",
                       size = 2.2, tip.length = 0.01)} +
  scale_fill_manual(values = grp_colors2, guide = "none") +
  scale_x_discrete(labels = group_labels) +
  labs(x = NULL, y = "Module Eigengene") +
  theme_pub2() +
  theme(axis.text.x = element_text(size = 6.5, color = "black"))


p_sen <- ggplot(df_ab, aes(x = Turquoise, y = senescence, color = group)) +
  geom_point(size = 0.4, alpha = 0.4) +
  geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey80",
              linewidth = 0.5) +
  scale_color_manual(values = grp_colors2, name = "Group") +
  annotate("text", x = Inf, y = Inf, label = anno_text,
           hjust = 1.05, vjust = 1.2, size = 2.3, family = "Helvetica",
           color = "black", parse = TRUE) +
  labs(x = "Module Eigengene", y = "Senescence Score") +
  theme_pub2() +
  theme(legend.position = "bottom",
        legend.margin = margin(t = 1)) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1), nrow = 2))


kegg_top_dot <- kegg_top %>%
  mutate(pathway_wrapped = str_wrap(pathway_label, width = 35),
         pathway_wrapped = reorder(pathway_wrapped, -p.adjust))

p_kegg <- ggplot(kegg_top_dot, aes(x = GeneRatio_num, y = pathway_wrapped,
                                   size = Count, color = neg_log10_padj)) +
  geom_point(alpha = 0.85) +
  scale_color_gradient(low = "#FFCDD2", high = "#B71C1C",
                       name = expression(-log[10](FDR))) +
  scale_size_continuous(range = c(1.5, 5.0), name = "Count") +
  scale_x_continuous(labels = function(x) sprintf("%.0f%%", x * 100),
                     expand = expansion(mult = c(0.1, 0.15))) +
  labs(x = "Gene Ratio", y = NULL) +
  theme_pub2() +
  theme(axis.text.y = element_text(size = 7.5, color = "black", lineheight = 0.85),
        panel.grid.major.y = element_line(linewidth = 0.15, color = "grey92"),
        panel.grid.major.x = element_line(linewidth = 0.15, color = "grey92"),
        legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(t = 2)) +
  guides(color = guide_colorbar(order = 1, barheight = 0.4, barwidth = 3.0),
         size = guide_legend(order = 2, override.aes = list(color = "grey50")))


p_ppi <- ggraph(lay_ppi) +
  geom_edge_link(alpha = 0.08, colour = "grey60", linewidth = 0.45) +
  geom_mark_hull(data = filter(lay_ppi, pathway != "Other"),
                 aes(x = x, y = y, fill = pathway, group = pathway),
                 concavity = 4, expand = unit(2.5, "mm"),
                 alpha = 0.12, color = NA, show.legend = FALSE) +
  geom_node_point(aes(color = pathway, size = degree), alpha = 0.85) +
  geom_node_text(aes(label = node_label), repel = TRUE, size = 2.3,
                 fontface = "italic", colour = "#1A1A1A",
                 segment.color = "grey60", segment.size = 0.15,
                 max.overlaps = 15) +
  scale_color_manual(values = pathway_colors, name = "PPI Pathways") +
  scale_fill_manual(values = pathway_colors) +
  scale_size_continuous(range = c(0.8, 4), name = "Degree") +
  theme_void(base_family = "Helvetica") +
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = 7.5, face = "bold"),
        legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm"),
        plot.margin = margin(2, 2, 2, 2)) +
  guides(color = guide_legend(override.aes = list(size = 3), order = 1, nrow = 2),
         size = guide_legend(order = 2))


# ============================================================
# 组合: row1 = ME11 | ME14; row2 = (box/sen) | KEGG; row3 = PPI
# ============================================================

col_left <- (p_box / p_sen) + plot_layout(heights = c(1.2, 1))

row2 <- (col_left | p_kegg) + plot_layout(widths = c(1.2, 1.8))



fig <- (p1 | p2) / row2 / p_ppi +
  plot_layout(heights = c(1, 1.2, 1.2)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10,
                                hjust = 0, vjust = 1))


# ---- 统计摘要 ----

sink("out/taco/fig6_stats.txt", split = TRUE)

cat("=== Fig6 stats ===\n")

cat("\n(A)(B) ME11 (tan) / ME14 (midnightblue) vs residual dAge (v2 WGCNA; Spearman per group):\n")

print(stats[, .(module, Group, n = ifelse(Group == "HC",
                nrow(df[G == "HC"]), nrow(df[G == "EOPD"])), rho, p)])

cat("\nold-caliber values (delta_yu, for reference; same eigengene columns,\n")
cat("then cited under RData column names): ME11 (tan) EOPD rho=-0.34 P=2.6e-4;\n")
cat("ME14 (midnightblue) EOPD rho=+0.27 P=4.0e-3 (see phase3_results/table_ME12_ME15_tAge_correlation.csv)\n")

cat("\n(C)-(F) turquoise panels: fig_data_combined.rds unchanged (reuse).\n")

cat("senescence annotation:", anno_text, "\n")

sink()



ggsave("out/figs/publication/Fig6_programs_network.pdf", fig,
       width = 7.08, height = 9.5, dpi = 300, device = cairo_pdf)

cat(">>> Figure saved: out/figs/publication/Fig6_programs_network.pdf\n>>> Done.\n")
