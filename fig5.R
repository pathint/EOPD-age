
# ============================================================
# Figure 5: Immunosenescence underlies the accelerated aging signature
#
# 2x2 combination:
#   (a) CIBERSORT bridge heatmap (DeltaAge ~ immune cells; all / EOPD)
#   (b) WGCNA module bridge heatmap (ME <-> color; all / EOPD)
#   (c) EP-specific gene forest (residual-based rho_all vs rho_EP)
#   (d) scRNA CD8 subset proportions (within-CD8, per sample)
#
# Data:
#   out/taco/bridge_cibersort_stats.csv
#   ../wgcna_results_v2/n8000_p5/wgcna.RData
#     (23-module bulk network; same source as Fig. 6A panels.
#      Module numbering follows the project convention ME0-ME22 used
#      in Fig. 6 and Tables S6/S7 (turquoise = ME0, ..., grey = ME22);
#      project MEk corresponds to RData column ME(k+1), project ME22
#      (grey) to RData column ME0.)
#   out/taco/tAge_raw_results.rds
#     (residual delta + group labels, Fig. 1 caliber: Group x AgeGroup)
#   ../limma_voom_results/interaction_genes_EP_tAge_correlation_residual.csv
#   ../scRNA/cd8_subset_proportions.csv
#
# Output:
#   out/figs/publication/Fig5_immunosenescence.pdf
#   out/taco/fig5_stats.txt
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(data.table)
})

dir.create(
  "out/figs/publication",
  recursive = TRUE,
  showWarnings = FALSE
)

# ---- (a)(b) Bridge results (residual-based; YuGene only) ----

resA <- fread("out/taco/bridge_cibersort_stats.csv")[
  model == "YuGene"
]

# ---- (b) WGCNA module bridge (v2 23-module network; recomputed here) ----
# MEs from the same RData as Fig. 6A; group labels from the updated tAge
# results (Fig. 1 caliber). Bridge model identical to S05_bridge_formal.R:
# lm(delta_z ~ feature_z + age + SEX) on baseline samples; BH per scope.

wgcna_env <- new.env()
load("../wgcna_results_v2/n8000_p5/wgcna.RData", envir = wgcna_env)

# code -> color; project numbering: colored modules ME0..ME21 in color-code
# order (grey excluded from the count), grey = ME22
code_color <- unique(data.frame(
  code = wgcna_env$net$colors,
  color = wgcna_env$moduleColors
))
code_color <- code_color[order(code_color$code), ]
proj_of <- setNames(rep(NA_character_, nrow(code_color)), code_color$color)
is_grey <- code_color$color == "grey"
proj_of[!is_grey] <- paste0("ME", seq_len(sum(!is_grey)) - 1)
proj_of[is_grey] <- "ME22"

# WGCNA ME (project label) <-> module color; label -> RData column
me_col <- setNames(code_color$color, proj_of[code_color$color])
rdata_col <- setNames(paste0("ME", code_color$code), proj_of[code_color$color])

d <- as.data.table(readRDS("out/taco/tAge_raw_results.rds"))
d[, PATNO := as.character(PATNO)]
hc_fit <- lm(yugene_diff_EN_tAge ~ age_at_visit, data = d[Group == "HC"])
d[, delta := yugene_diff_EN_tAge -
    (coef(hc_fit)[1] + coef(hc_fit)[2] * age_at_visit)]
d[, G3 := NA_character_]
d[Group == "HC", G3 := "HC"]
d[Group == "PD" & AgeGroup == "EOPD", G3 := "EOPD"]
d[Group == "PD" & AgeGroup == "LOPD", G3 := "LOPD"]

me_df <- as.data.table(
  as.data.frame(wgcna_env$MEs),
  keep.rownames = "wkey"
)
me_df[, PATNO := sub("PPMI_([0-9]+)_.+", "\\1", wkey)]
me_df[, EVENT_ID := sub("PPMI_[0-9]+_", "", wkey)]

bl <- merge(
  me_df,
  d[
    EVENT_ID == "BL" & !is.na(G3) & is.finite(delta) &
      is.finite(age_at_visit) & !is.na(SEX),
    .(PATNO, EVENT_ID, G3, delta, age = age_at_visit, SEX)
  ],
  by = c("PATNO", "EVENT_ID")
)

resB <- rbindlist(lapply(names(rdata_col), function(lab) {
  x <- bl[[rdata_col[[lab]]]]
  if (anyNA(x) || sd(x) == 0) return(NULL)
  bl[, xz := as.numeric(scale(x))]
  fit_one <- function(t2, scope) {
    t2[, yz := as.numeric(scale(delta))]
    co <- summary(lm(yz ~ xz + age + SEX, data = t2))$coefficients
    if (!"xz" %in% rownames(co)) {
      return(data.table(feature = lab, scope = scope,
                        n = nrow(t2), est = NA_real_, p = NA_real_))
    }
    data.table(feature = lab, scope = scope,
               n = nrow(t2),
               est = co["xz", "Estimate"],
               p = co["xz", "Pr(>|t|)"])
  }
  rbind(fit_one(copy(bl), "all"), fit_one(copy(bl[G3 == "EOPD"]), "EOPD"))
}))
resB[, padj := p.adjust(p, "BH"), by = scope]
resB[, model := "YuGene"]
fwrite(resB, "out/taco/bridge_wgcna23_stats.csv")

# per-module Spearman vs delta (SI Table S6 mapping; HC fills rho_all)
sp <- rbindlist(lapply(names(rdata_col), function(lab) {
  rbindlist(lapply(c("HC", "EOPD"), function(g) {
    s <- bl[G3 == g]
    ct <- suppressWarnings(cor.test(s[[rdata_col[[lab]]]], s$delta,
                                    method = "spearman"))
    data.table(module = lab, color = unname(me_col[lab]),
               Group = g, n = nrow(s),
               rho = as.numeric(ct$estimate), p = ct$p.value)
  }))
}))
fwrite(sp, "out/taco/wgcna23_spearman.csv")

# ---- (c) EP gene recheck (residual-based) ----

resC <- fread(
  "../limma_voom_results/interaction_genes_EP_tAge_correlation_residual.csv"
)

narr <- c(
  "TIMP1",
  "PCGF3",
  "HLA-DQB2",
  "TNNC2",
  "RN7SL336P",
  "KIR3DL2",
  "CXCL5"
)

# ---- (d) CD8 subset proportions ----

cd8 <- fread("../scRNA/cd8_subset_proportions.csv")

cd8[
  ,
  group := factor(
    group,
    levels = c(
      "HC",
      "LOPD",
      "EOPD_Untreated",
      "EOPD_Treated"
    )
  )
]

# ---- Statistical summary ----

sink("out/taco/fig5_stats.txt", split = TRUE)

cat("=== Fig5 stats (YuGene, residual) ===\n")

cat("\n(a) CIBERSORT bridge, padj<0.05 (BH per scope):\n")
print(resA[padj < 0.05][order(model, scope, p)])

cat("\n(b) WGCNA bridge (v2 23-module network, Fig. 1-caliber labels):\n")
cat("    n(all)=", resB[scope == "all"][1, n],
    " n(EOPD)=", resB[scope == "EOPD"][1, n], "\n", sep = "")
cat("    numbering audit (project label <- RData column):\n")
print(data.table(
  feature = names(rdata_col),
  color = unname(me_col[names(rdata_col)]),
  rdata_column = unname(rdata_col)
))
print(resB[order(scope, p)])
cat("    padj<0.05 rows:", resB[padj < 0.05, .N], "\n")

cat(
  "\n(c) EP gene recheck (residual): ",
  "20/51 padj_EP<0.05; narrative genes:\n",
  sep = ""
)

print(
  resC[
    gene_name %in% narr,
    .(
      gene_name,
      rho_all,
      rho_EP,
      p_EP,
      padj_EP,
      rho_EP_old,
      padj_EP_old,
      survived
    )
  ]
)

cat("\n(d) CD8 within-pool proportions per sample:\n")

print(
  dcast(
    cd8[
      subset %in% c("CD8 Naive", "CD8 TEM")
    ],
    sample + group ~ subset,
    value.var = "prop"
  )
)

cat(
  "NOTE (d): n=2-4 donors/group; descriptive only. ",
  "Manuscript v0.1 claim\n",
  "('reduced naive / increased TEM in untreated EOPD vs HC') ",
  "is CONTRADICTED\n",
  "by both denominators: EOPD retains naive (36-44% vs HC 27%); ",
  "LOPD is the\n",
  "TEM-skewed group (naive 2.5%, TEM 94%). ",
  "Narrative rewrite required.\n",
  sep = ""
)

sink()

# ============================================================
# Plotting
# ============================================================

theme_pub <- theme_minimal(base_size = 8) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(
      color = "black",
      size = 7
    ),
    axis.title = element_text(
      color = "black",
      size = 8
    ),
    legend.key.size = unit(0.35, "cm"),
    plot.margin = margin(4, 4, 4, 4, "pt")
  )

# ---- Heatmap function ----

heat_panel <- function(res, row_levels, row_labels, title) {

  res[,
    col_f := factor(scope,
      levels = c("all", "EOPD"),
      labels = c("All", "EOPD"))
  ]

  res[,
    feat_f := factor(row_labels[feature],
      levels = row_labels[row_levels])
  ]

  res[
    ,
    star := fcase(
      padj < 0.001, "***",
      padj < 0.01, "**",
      padj < 0.05, "*",
      default = ""
    )
  ]

  ggplot(
    res,
    aes(
      x = col_f,
      y = feat_f,
      fill = pmax(pmin(est, 0.5), -0.5)
    )
  ) +
    geom_tile(
      color = "white",
      linewidth = 0.5
    ) +
    geom_text(
      aes(label = star),
      size = 2.6,
      color = "black"
    ) +
    scale_fill_gradient2(
      low = "#2980B9",
      mid = "white",
      high = "#E74C3C",
      midpoint = 0,
      limits = c(-0.5, 0.5),
      name = "Std. effect"
    ) +
    labs(
      title = title,
      x = NULL,
      y = NULL
    ) +
    theme_pub +
    theme(
      axis.text.x = element_text(
        angle = 0,
        hjust = 0.5
      )
    )
}

# ---- (a) CIBERSORT ----

ordA <- resA[scope == "all"][order(est), feature]

labA <- setNames(ordA, ordA)

pA <- heat_panel(
  resA,
  ordA,
  labA,
  NULL
)

# ---- (b) WGCNA ----

ordB <- resB[scope == "all"][order(est), feature]

labB <- setNames(
  paste0(ordB, " (", me_col[ordB], ")"),
  ordB
)

pB <- heat_panel(
  resB,
  ordB,
  labB,
  NULL
)

# ---- (c) EP gene forest plot ----

rc <- resC[gene_name %in% narr][order(-abs(rho_EP))]

rc[,
  gene_f := factor(
    gene_name,
    levels = rev(gene_name)
  )
]

rc_long <- melt(
  rc[,
    .(
      gene_f,
      rho_all,
      rho_EP,
      padj_EP
    )
  ],
  id.vars = c("gene_f", "padj_EP"),
  measure.vars = c("rho_all", "rho_EP"),
  variable.name = "scope",
  value.name = "rho"
)

rc_long[,
  scope := factor(
    scope,
    levels = c("rho_all", "rho_EP"),
    labels = c("All", "EOPD-only")
  )
]

rc[,
  star := fcase(
    padj_EP < 0.001, "***",
    padj_EP < 0.01, "**",
    padj_EP < 0.05, "*",
    default = ""
  )
]

pC <- ggplot(
  rc_long,
  aes(
    x = rho,
    y = gene_f,
    color = scope,
    shape = scope
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.3,
    color = "grey40"
  ) +
  geom_point(
    position = position_dodge(width = 0.55),
    size = 1.8
  ) +
  geom_text(
    data = rc,
    aes(
      x = 0.32,
      y = gene_f,
      label = star
    ),
    inherit.aes = FALSE,
    size = 2.6,
    color = "black"
  ) +
  scale_color_manual(
    values = c(
      "All" = "#2C3E50",
      "EOPD-only" = "#E74C3C"
    )
  ) +
  scale_shape_manual(
    values = c(
      "All" = 16,
      "EOPD-only" = 17
    )
  ) +
  scale_x_continuous(
    limits = c(-0.35, 0.4)
  ) +
  labs(
    x = expression(
      paste(
        "Spearman ",
        rho,
        " with ",
        Delta,
        "Age"
      )
    ),
    y = NULL,
    color = NULL,
    shape = NULL
  ) +
  theme_pub +
  theme(
    # Complete plotting-area border
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.5
    ),

    # Show x/y axis ticks
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.4
    ),
    axis.ticks.length = unit(2, "pt"),

    # Avoid duplicating the panel border with axis lines
    axis.line = element_blank(),

    legend.position = c(0.02, 0.98),
    legend.justification = c("left", "top")
  )

# ---- (d) CD8 subset proportions (per sample) ----

grp_col <- c(
  "HC" = "#A0A0A0",
  "LOPD" = "#F39C12",
  "EOPD_Untreated" = "#E74C3C",
  "EOPD_Treated" = "#F1948A"
)

dsub <- cd8[subset %in% c("CD8 Naive", "CD8 TEM")]

dsub[,
  subset_f := factor(subset,
    levels = c("CD8 Naive", "CD8 TEM"))
]

pD <- ggplot(
  dsub,
  aes(
    x = group,
    y = prop,
    color = group
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.55,
    linewidth = 0.4,
    fill = "white",
    alpha = 0.6
  ) +
  geom_jitter(
    width = 0.1,
    size = 1.3,
    shape = 16
  ) +
  facet_wrap(
    ~ subset_f,
    nrow = 1
  ) +
  scale_color_manual(
    values = grp_col,
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c(
      "HC",
      "LOPD",
      "EOPD\nUntr.",
      "EOPD\nTreat."
    )
  ) +
  scale_y_continuous(
    labels = scales::percent
  ) +
  labs(
    x = NULL,
    y = "Proportion of CD8+ cells"
  ) +
  theme_pub +
  theme(
    # Separate complete border for each facet
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.5
    ),

    # Show x/y axis ticks
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.4
    ),
    axis.ticks.length = unit(2, "pt"),

    # Avoid duplicating the panel border with axis lines
    axis.line = element_blank(),

    # Facet strip
    strip.text = element_text(
      face = "bold",
      size = 8
    ),
    strip.background = element_rect(
      fill = "grey92",
      color = NA
    ),

    # Rotate group labels counterclockwise by 90 degrees
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      color = "black",
      size = 7
    )
  )

# ============================================================
# Combine panels
# ============================================================

fig <- (pA | pB) / (pC | pD) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 10,
      hjust = 0,
      vjust = 1
    )
  )

# ============================================================
# Save
# ============================================================

ggsave(
  "out/figs/publication/Fig5_immunosenescence.pdf",
  fig,
  width = 7.08,
  height = 5.4,
  dpi = 300,
  device = cairo_pdf
)

cat(
  ">>> Figure saved: out/figs/publication/Fig5_immunosenescence.pdf\n",
  ">>> Done.\n"
)

