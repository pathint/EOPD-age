# ============================================================
# figS2_new.R — Supplementary Fig. S2: milestone Cox forest
#
# Canonical data: age/out/taco/cox_milestones_canonical.csv
#   (stats_supplement_new.R; fig4_new.R caliber, residual DeltaAge).
# Four clinical milestones, full PD cohort versus EOPD-only.
#
# Output:
#   age/out/figs/si/FigS2_d2_forest.pdf
#   age/out/taco/figS2_new_stats.txt
# ============================================================

setwd("~/Documents/res/pd/ep/workspace")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

dir.create("mimoclaw_workspace/age/out/figs/si",
           recursive = TRUE, showWarnings = FALSE)

res <- fread("mimoclaw_workspace/age/out/taco/cox_milestones_canonical.csv")

ep_lab <- c(
  E1_u3_worsen10 = "UPDRS-III worsening \u2265 10",
  E2_moca_lt26 = "MoCA < 26",
  E3_ledd_init = "LEDD initiation",
  E4_hy_ge3 = "H&Y \u2265 3"
)

res[, endpoint_label := factor(ep_lab[endpoint], levels = rev(ep_lab))]
res[, scope := factor(scope, levels = c("All PD", "EOPD-only"))]
res[, row_lab := sprintf("%s \u2014 %s (n = %d, %d events)",
                         endpoint_label, scope, n, events)]
res[, row_lab := factor(row_lab, levels = rev(row_lab))]
res[, hr_lab := sprintf("%.2f (%.2f\u2013%.2f), P = %.3g",
                        hr, lwr, upr, p)]
res[events < 10, hr_lab := paste0(hr_lab, " *")]

theme_pub <- theme_minimal(base_size = 8) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(color = "black", size = 7),
    axis.title = element_text(color = "black", size = 8),
    legend.position = "none",
    plot.margin = margin(4, 4, 4, 4, "pt")
  )

p <- ggplot(res, aes(x = hr, y = row_lab, color = scope)) +
  geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, color = "grey55") +
  geom_errorbarh(aes(xmin = lwr, xmax = upr), height = 0.18, linewidth = 0.45) +
  geom_point(size = 1.7) +
  geom_text(aes(label = hr_lab), vjust = -0.9, size = 2.2, show.legend = FALSE) +
  scale_color_manual(values = c("All PD" = "#4D4D4D", "EOPD-only" = "#E74C3C")) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3)) +
  labs(x = "Hazard ratio per SD of baseline \u0394Age (log scale)",
       y = NULL) +
  theme_pub +
  theme(axis.text.y = element_text(size = 6.5),
        plot.caption = element_text(hjust = 0, size = 6))

ggsave("mimoclaw_workspace/age/out/figs/si/FigS2_d2_forest.pdf", p,
       width = 7.08, height = 2.6, device = cairo_pdf)

stats_lines <- c(
  "=== FigS2 (new) stats: milestone Cox forest (canonical caliber) ===",
  "Data: age/out/taco/cox_milestones_canonical.csv (stats_supplement_new.R)",
  "",
  tsv <- apply(res[, .(scope, endpoint, n, events, hr, lwr, upr, p,
                       zph_p_delta, zph_p_global, note)],
               1, function(r) paste(r, collapse = "\t"))
)
writeLines(stats_lines, "mimoclaw_workspace/age/out/taco/figS2_new_stats.txt")
cat(paste(stats_lines, collapse = "\n"), "\n>>> DONE\n")
