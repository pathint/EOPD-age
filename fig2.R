
# ============================================================
# Figure 2: Age acceleration defines a biological axis across
#           the chronological onset divide
#
# 2 x 2 panels (YuGene model; residual age)
#
# (a) Delta Age vs age at onset: scatter + linear regression
# (b) EP/LP violin + Q75 threshold
# (c) High Delta Age (>= Q75) enrichment: Fisher's exact test
# (d) Within-group severity gradient: UPDRS-III ~ delta_z
#
# Input:
#   out/taco/tAge_raw_results.rds
#
# Data structure:
#   Group: HC / PD
#   AgeGroup: EC / LC / EOPD / LOPD
#
# Delta Age:
#   delta = observed tAge - predicted tAge from HC model
#   HC model fitted using all HC visits
#
# Analysis set:
#   PD baseline (BL), with non-missing UPDRS-III and SEX
#
# Q75:
#   Defined in the analysis set
#
# Outputs:
#   out/figs/publication/Fig2_biological_axis.pdf
#   out/taco/fig2_stats.txt
#   out/taco/tAge_raw_with_deltaAge.rds
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(data.table)
  library(nlme)
  library(grid)
  library(scales)
})

# ============================================================
# 1. Paths and parameters
# ============================================================

input_file <- "out/taco/tAge_raw_results.rds"

fig_dir <- "out/figs/publication"
out_dir <- "out/taco"

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fig_file <- file.path(fig_dir, "Fig2_biological_axis.pdf")
stats_file <- file.path(out_dir, "fig2_stats.txt")
delta_file <- file.path(out_dir, "tAge_raw_with_deltaAge.rds")

# Column names
age_col <- "age_at_visit"
tage_col <- "yugene_diff_EN_tAge"
id_col <- "PATNO"
group_col <- "Group"
agegroup_col <- "AgeGroup"
visit_col <- "EVENT_ID"
onset_col <- "ageonset"
updrs_col <- "updrs3_score"
sex_col <- "SEX"

# Colors
grp_col <- c(
  EP = "#E74C3C",
  LP = "#F39C12"
)

grp_lab <- c(
  EP = "EOPD",
  LP = "LOPD"
)

# ============================================================
# 2. Read and prepare data
# ============================================================

d <- as.data.table(readRDS(input_file))

required_cols <- c(
  age_col, tage_col, id_col,
  group_col, agegroup_col, visit_col,
  onset_col, updrs_col, sex_col
)

missing_cols <- setdiff(required_cols, names(d))

if (length(missing_cols) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

d[, PATNO := as.character(get(id_col))]
d[, Group := as.character(get(group_col))]
d[, AgeGroup := as.character(get(agegroup_col))]
d[, ageonset_num := suppressWarnings(
  as.numeric(as.character(get(onset_col)))
)]

# Keep only valid HC / PD observations
d <- d[
  Group %in% c("HC", "PD") &
    is.finite(get(age_col)) &
    is.finite(get(tage_col))
]

# Check group composition
cat("\nGroup composition:\n")
print(d[, .N, by = .(Group, AgeGroup)][order(Group, AgeGroup)])

# ============================================================
# 3. HC reference model and Delta Age calculation
# ============================================================

hc <- d[Group == "HC"]

if (nrow(hc) < 3 || uniqueN(hc[[age_col]]) < 2) {
  stop("Insufficient HC observations for linear regression.")
}

fit_hc <- lm(
  yugene_diff_EN_tAge ~ age_at_visit,
  data = hc
)

# Predicted tAge for all observations using the HC reference model
d[, predicted_tAge := predict(
  fit_hc,
  newdata = .SD
)]

# Residual age
d[, delta := yugene_diff_EN_tAge - predicted_tAge]

# Save data with predicted tAge and Delta Age
saveRDS(d, delta_file)

# ============================================================
# 4. Define PD baseline data and analysis set
# ============================================================

# PD baseline with known age at onset
pd <- d[
  Group == "PD" &
    EVENT_ID == "BL" &
    is.finite(ageonset_num)
]

pd[, onset := ageonset_num]
pd[, age_bl := age_at_visit]

# Use the existing AgeGroup classification
# EOPD -> EP; LOPD -> LP
pd[, G := fcase(
  AgeGroup == "EOPD", "EP",
  AgeGroup == "LOPD", "LP",
  default = NA_character_
)]

pd <- pd[
  G %in% c("EP", "LP") &
    is.finite(delta)
]

pd[, G := factor(G, levels = c("EP", "LP"))]

# Analysis set: PD BL with non-missing UPDRS-III and SEX
dd <- pd[
  !is.na(get(updrs_col)) &
    !is.na(get(sex_col)) &
    is.finite(get(updrs_col))
]

dd[, delta_z := as.numeric(scale(delta))]

if (nrow(dd) < 3) {
  stop("Insufficient observations in the analysis set.")
}

# Q75 defined in the analysis set
q75 <- as.numeric(quantile(dd$delta, 0.75, na.rm = TRUE))
dd[, high := delta >= q75]

# ============================================================
# 5. Statistics
# ============================================================

sink(stats_file, split = TRUE)

cat("=== Fig2 stats: biological axis across onset divide ===\n")
cat("Model: YuGene residual age\n")
cat("Delta Age = observed tAge - predicted tAge from all HC visits\n\n")

cat(sprintf(
  "HC reference model: n_samples=%d; n_subjects=%d\n",
  nrow(hc), uniqueN(hc$PATNO)
))

cat(sprintf(
  "PD BL n=%d (EP %d / LP %d); analysis set n=%d (EP %d / LP %d); Q75 = %.2f yr\n\n",
  nrow(pd),
  sum(pd$G == "EP"),
  sum(pd$G == "LP"),
  nrow(dd),
  sum(dd$G == "EP"),
  sum(dd$G == "LP"),
  q75
))

# ---- HC reference model ----

cat("--- HC reference model: tAge ~ age ---\n")
print(summary(fit_hc))

# ---- (a) Dose-response: Delta Age vs onset ----

bla <- pd[
  is.finite(onset) &
    is.finite(delta)
]

st <- cor.test(
  bla$onset,
  bla$delta,
  method = "spearman",
  exact = FALSE
)

cat(sprintf(
  "\na) Dose-response: Spearman rho = %.3f, P = %.2e (BL n=%d)\n",
  unname(st$estimate),
  st$p.value,
  nrow(bla)
))

# Mixed model using all PD visits
pd_all <- d[
  Group == "PD" &
    is.finite(ageonset_num) &
    is.finite(delta) &
    is.finite(age_at_visit) &
    !is.na(SEX) &
    !is.na(PATNO)
]

pd_all[, onset := ageonset_num]

if (uniqueN(pd_all$PATNO) < 2) {
  stop("Insufficient PD subjects for mixed-effects model.")
}

m_mixed <- lme(
  delta ~ onset + age_at_visit + SEX,
  random = ~ 1 | PATNO,
  data = pd_all,
  na.action = na.omit,
  method = "REML"
)

c2 <- summary(m_mixed)$tTable

cat(sprintf(
  "   Mixed model (all visits, n=%d; subjects=%d): onset estimate = %.3f /yr, P = %.2e\n",
  nrow(pd_all),
  uniqueN(pd_all$PATNO),
  c2["onset", "Value"],
  c2["onset", "p-value"]
))

# ---- (c) High Delta Age enrichment ----

ft <- fisher.test(
  table(
    factor(dd$G, levels = c("LP", "EP")),
    factor(dd$high, levels = c(FALSE, TRUE))
  )
)

# OR expressed as EP vs LP
ft_or <- if (ft$estimate < 1) {
  1 / unname(ft$estimate)
} else {
  unname(ft$estimate)
}

cat(sprintf(
  "\nc) High Delta Age (>= Q75): EP %.1f%% vs LP %.1f%%; OR (EP vs LP) = %.2f, Fisher P = %.2e\n",
  100 * mean(dd[G == "EP"]$high),
  100 * mean(dd[G == "LP"]$high),
  ft_or,
  ft$p.value
))

cat(sprintf(
  "   LP share among high Delta Age = %.1f%%\n",
  100 * mean(dd[high == TRUE]$G == "LP")
))

# ---- (d) Within-group severity gradient ----

cat("\nd) Within-group severity gradient: UPDRS-III ~ delta_z + age_bl + SEX\n")

est_ep <- est_lp <- NA_real_
p_ep <- p_lp <- NA_real_

for (g in c("EP", "LP")) {

  sub <- dd[G == g]

  if (nrow(sub) < 4) {
    cat(sprintf("   %s: insufficient observations (n=%d)\n", g, nrow(sub)))
    next
  }

  mm <- lm(
    updrs3_score ~ delta_z + age_bl + SEX,
    data = sub
  )

  cc <- summary(mm)$coefficients

  if ("delta_z" %in% rownames(cc)) {

    if (g == "EP") {
      est_ep <- cc["delta_z", "Estimate"]
      p_ep <- cc["delta_z", "Pr(>|t|)"]
    }

    if (g == "LP") {
      est_lp <- cc["delta_z", "Estimate"]
      p_lp <- cc["delta_z", "Pr(>|t|)"]
    }

    cat(sprintf(
      "   %s (n=%d; subjects=%d): estimate = %.2f /SD, P = %.3f\n",
      g,
      nrow(sub),
      uniqueN(sub$PATNO),
      cc["delta_z", "Estimate"],
      cc["delta_z", "Pr(>|t|)"]
    ))
  }
}

# ---- Incremental validity ----

m1 <- lm(
  updrs3_score ~ delta_z + G + age_bl + SEX,
  data = dd
)

m0 <- lm(
  updrs3_score ~ G + age_bl + SEX,
  data = dd
)

c1 <- summary(m1)$coefficients

g_row <- grep("^G", rownames(c1))[1]

cat(sprintf(
  "\nIncremental validity: delta_z P = %.4f; G(EP/LP) P = %.3f; dR2 = %.3f\n",
  c1["delta_z", "Pr(>|t|)"],
  c1[g_row, "Pr(>|t|)"],
  summary(m1)$r.squared - summary(m0)$r.squared
))

sink()

# ============================================================
# 6. Publication theme
#    Match line widths / point sizes with the previous figure
# ============================================================

theme_pub <- theme_classic(base_size = 10) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(color = "black", linewidth = 0.3),
    axis.ticks.length = unit(2, "pt"),
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(color = "black", size = 10),

    legend.background = element_rect(
      fill = alpha("white", 0.85),
      color = NA
    ),
    legend.key.size = unit(0.35, "cm"),
    legend.text = element_text(size = 9),
    legend.title = element_blank(),

    plot.margin = margin(5, 8, 5, 5, "pt")
  )

# ============================================================
# 7. (a) Delta Age vs age at onset
# ============================================================

fit_a <- lm(delta ~ onset, data = bla)

xr <- seq(
  min(bla$onset),
  max(bla$onset),
  length.out = 200
)

pr_a <- predict(
  fit_a,
  newdata = data.frame(onset = xr),
  interval = "confidence",
  level = 0.95
)

lm_a <- data.table(
  x = xr,
  fit = pr_a[, "fit"],
  lwr = pr_a[, "lwr"],
  upr = pr_a[, "upr"]
)

# Italic P in plotmath expression
label_a <- sprintf(
  "rho == %.2f ~~ italic(P) == %.1e",
  unname(st$estimate),
  st$p.value
)

pA <- ggplot(
  bla,
  aes(x = onset, y = delta)
) +

  geom_point(
    aes(color = G),
    size = 1.1,
    alpha = 0.65,
    shape = 16
  ) +

  geom_ribbon(
    data = lm_a,
    aes(x = x, ymin = lwr, ymax = upr),
    alpha = 0.13,
    fill = "grey30",
    inherit.aes = FALSE
  ) +

  geom_line(
    data = lm_a,
    aes(x = x, y = fit),
    color = "black",
    linewidth = 0.9,
    inherit.aes = FALSE
  ) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5,
    color = "grey40"
  ) +

  geom_vline(
    xintercept = 50,
    linetype = "dotted",
    linewidth = 0.5,
    color = "grey40"
  ) +

  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.5,
    label = label_a,
    parse = TRUE,
    size = 3,
    color = "black"
  ) +

  scale_color_manual(
    values = grp_col,
    breaks = c("EP", "LP"),
    labels = grp_lab
  ) +

  labs(
    x = "Age at onset (yr)",
    y = expression(paste(Delta, "Age (yr)")),
    color = NULL
  ) +

  theme_pub +

  theme(
    legend.position = c(0.98, 0.98),
    legend.justification = c("right", "top")
  )

# ============================================================
# 8. (b) EP/LP violin + Q75 threshold
# ============================================================

label_q75 <- sprintf(
  "Q75 == %.2f",
  q75
)

pB <- ggplot(
  dd,
  aes(x = G, y = delta, fill = G)
) +

  geom_violin(
    alpha = 0.5,
    linewidth = 0.6,
    width = 0.9
  ) +

  geom_boxplot(
    width = 0.25,
    alpha = 0.7,
    outlier.shape = NA,
    linewidth = 0.5
  ) +

  geom_hline(
    yintercept = q75,
    linetype = "dashed",
    linewidth = 0.5,
    color = "grey30"
  ) +

  annotate(
    "text",
    x = 0.02,
    y = q75,
    hjust = 0,
    vjust = -0.6,
    label = label_q75,
    parse = TRUE,
    size = 3,
    color = "black"
  ) +

  scale_fill_manual(
    values = grp_col,
    labels = grp_lab,
    guide = "none"
  ) +

  scale_x_discrete(labels = grp_lab) +

  labs(
    x = NULL,
    y = expression(paste(Delta, "Age (yr)"))
  ) +

  theme_pub

# ============================================================
# 9. (c) High Delta Age enrichment
# ============================================================

prop <- dd[
  ,
  .(
    p = mean(high),
    n = .N
  ),
  by = G
]

prop[, se := sqrt(p * (1 - p) / n)]

label_c <- sprintf(
  "OR == %.2f ~~ italic(P) == %.1e",
  ft_or,
  ft$p.value
)

pC <- ggplot(
  prop,
  aes(x = G, y = p, fill = G)
) +

  geom_col(
    width = 0.6,
    alpha = 0.75
  ) +

  geom_errorbar(
    aes(
      ymin = pmax(p - se, 0),
      ymax = p + se
    ),
    width = 0.15,
    linewidth = 0.5
  ) +

  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.5,
    label = label_c,
    parse = TRUE,
    size = 3,
    color = "black"
  ) +

  scale_fill_manual(
    values = grp_col,
    guide = "none"
  ) +

  scale_x_discrete(labels = grp_lab) +

  scale_y_continuous(
    labels = scales::percent,
    limits = c(0, 0.6),
    expand = expansion(mult = c(0, 0.05))
  ) +

  labs(
    x = NULL,
    #y = "High-age-acceleration prop."
	y = expression(paste("High-", Delta, "Age proportion"))
  ) +

  theme_pub

# ============================================================
# 10. (d) Within-group severity gradient
# ============================================================

label_d <- sprintf(
  "EOPD:~italic(P) == %.3f ~~ LOPD:~italic(P) == %.3f",
  p_ep,
  p_lp
)

pD <- ggplot(
  dd,
  aes(x = delta_z, y = updrs3_score, color = G)
) +

  geom_point(
    size = 1.1,
    alpha = 0.5,
    shape = 16
  ) +

  geom_smooth(
    method = "lm",
    linewidth = 0.9,
    se = TRUE,
    alpha = 0.13
  ) +

  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.5,
    label = label_d,
    parse = TRUE,
    size = 3,
    color = "black"
  ) +

  scale_color_manual(
    values = grp_col,
    labels = grp_lab,
    name = NULL
  ) +

  labs(
    x = expression(paste(Delta, "Age (z-score)")),
    y = "UPDRS-III"
  ) +

  theme_pub +

  theme(
    legend.position = c(0.02, 0.90),
    legend.justification = c("left", "top")
  )

# ============================================================
# 11. Combine four panels and save
# ============================================================

fig <- (pA | pB) / (pC | pD) +

  plot_layout(
    widths = c(1, 1),
    heights = c(1, 1)
  ) +

  plot_annotation(
    tag_levels = "A"
  ) &

  theme(
    plot.tag = element_text(
      face = "bold",
      size = 11,
      hjust = 0,
      vjust = 1
    )
  )

ggsave(
  filename = fig_file,
  plot = fig,
  width = 6.5,
  height = 5.0,
  units = "in",
  dpi = 600,
  device = cairo_pdf
)

cat(
  "\n>>> Figure saved: ", fig_file,
  "\n>>> Statistics saved: ", stats_file,
  "\n>>> Delta Age data saved: ", delta_file,
  "\n>>> Done.\n",
  sep = ""
)

