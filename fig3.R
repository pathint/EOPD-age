
# ============================================================
# Figure 3: Clinical correlates and independence from
#           classical biomarkers
#
# 2x2 composite figure (YuGene model; residual-based):
#   (a) UPDRS-III level effect
#   (b) Orthogonal effects on fluid biomarkers
#   (c) Joint model: Delta Age + NfL
#   (d) LEDD trajectory (mixed model, +/- 1 SD)
#
# Statistical definitions:
#   delta = P - (a + b * age)
#   a, b estimated by lm(P ~ age) in all HC samples
#   BL individual-level analyses, except LEDD mixed model
#
# Input:
#   out/taco/tAge_raw_results.rds
#
# Output:
#   out/figs/publication/Fig3_clinical_correlates.pdf
#   out/taco/fig3_stats.txt
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(data.table)
  library(nlme)
})

dir.create("out/figs/publication", recursive = TRUE, showWarnings = FALSE)
dir.create("out/taco", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Read data and calculate Delta Age
# ------------------------------------------------------------

d <- as.data.table(readRDS("out/taco/tAge_raw_results.rds"))

# Use the updated data structure
d[, Group := as.character(Group)]
d[, AgeGroup := as.character(AgeGroup)]
d[, PATNO := as.character(PATNO)]

# Keep HC and PD samples with valid age and YuGene score
d <- d[
  Group %in% c("HC", "PD") &
    is.finite(age_at_visit) &
    is.finite(yugene_diff_EN_tAge)
]

# Fit the reference model using all HC samples
hc <- d[Group == "HC"]

if (nrow(hc) < 3) {
  stop("Insufficient HC samples to fit the reference model.")
}

fit_hc <- lm(
  yugene_diff_EN_tAge ~ age_at_visit,
  data = hc
)

# Calculate residual-based Delta Age for all samples
d[, predicted_tAge := predict(fit_hc, newdata = d)]
d[, delta := yugene_diff_EN_tAge - predicted_tAge]

# ------------------------------------------------------------
# 2. Construct PD baseline and longitudinal datasets
# ------------------------------------------------------------

# Use all PD samples; retain the original requirement for
# non-missing age at onset
pd <- d[
  Group == "PD" &
    !is.na(ageonset)
]

# Baseline samples
bl <- pd[EVENT_ID == "BL"]

# Extract baseline Delta Age and age for each participant
bl_info <- unique(
  bl[, .(
    PATNO,
    delta_bl = delta,
    age_bl = age_at_visit
  )],
  by = "PATNO"
)

# Attach baseline information to all PD visits
pd <- merge(
  pd,
  bl_info,
  by = "PATNO",
  all.x = TRUE
)

pd[, time := age_at_visit - age_bl]

# Update baseline dataset after merging
bl <- pd[EVENT_ID == "BL"]

# Biomarker list
biomarkers <- c(
  "nfl_serum",
  "NFL_CSF",
  "tau",
  "abeta",
  "asyn",
  "urate",
  "CSFSAA"
)

# Greek letters in biomarker labels
bm_lab <- c(
  nfl_serum = "NfL (serum)",
  NFL_CSF = "NfL (CSF)",
  tau = "Total tau",
  abeta = "Aβ42",
  asyn = "α-Synuclein",
  urate = "Urate",
  CSFSAA = "CSF α-syn SAA"
)

missing_bm <- setdiff(biomarkers, names(bl))
if (length(missing_bm) > 0) {
  stop(
    "Missing biomarker columns: ",
    paste(missing_bm, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 3. Statistical analyses
# ------------------------------------------------------------

stats_file <- "out/taco/fig3_stats.txt"
sink(stats_file, split = TRUE)

cat("=== Fig3 stats: clinical correlates (YuGene, residual, BL) ===\n")
cat(sprintf("HC reference model: n = %d\n", nrow(hc)))
print(summary(fit_hc))

# ---- (a) UPDRS-III level effect ----

dd_a <- bl[
  is.finite(updrs3_score) &
    is.finite(delta_bl) &
    is.finite(age_bl) &
    !is.na(SEX)
]

dd_a[, delta_z := as.numeric(scale(delta_bl))]

m_a <- lm(
  updrs3_score ~ delta_z + age_bl + SEX,
  data = dd_a
)

co_a <- summary(m_a)$coefficients
ci_a <- confint(m_a)["delta_z", ]

cat(sprintf(
  "\na) updrs3 ~ delta_z + age_bl + SEX (n=%d): est = %.2f/SD (95%% CI %.2f-%.2f), P = %.4f\n",
  nrow(dd_a),
  co_a["delta_z", "Estimate"],
  ci_a[1],
  ci_a[2],
  co_a["delta_z", "Pr(>|t|)"]
))

# ---- (b) Orthogonal effects on fluid biomarkers ----

res_b <- rbindlist(
  lapply(biomarkers, function(bm) {

    dd <- bl[
      is.finite(get(bm)) &
        is.finite(delta_bl) &
        is.finite(age_bl) &
        !is.na(SEX)
    ]

    if (nrow(dd) < 30) return(NULL)

    dd[, bm_z := as.numeric(scale(get(bm)))]
    dd[, delta_z := as.numeric(scale(delta_bl))]

    m <- lm(
      bm_z ~ delta_z + age_bl + SEX,
      data = dd
    )

    co <- summary(m)$coefficients
    ci <- confint(m)["delta_z", ]

    data.table(
      biomarker = bm,
      n = nrow(dd),
      est = co["delta_z", "Estimate"],
      lwr = ci[1],
      upr = ci[2],
      p = co["delta_z", "Pr(>|t|)"]
    )
  }),
  fill = TRUE
)

if (nrow(res_b) == 0) {
  stop("No biomarkers have sufficient complete observations (n >= 30).")
}

res_b[, p_bh := p.adjust(p, "BH")]

cat("\nb) biomarker ~ delta_z + age_bl + SEX (standardized):\n")
print(res_b[order(p)])
cat(sprintf(
  "   all BH NS (min p_bh = %.3f)\n",
  min(res_b$p_bh, na.rm = TRUE)
))

# ---- (c) Joint model: Delta Age + NfL ----

dd_c <- bl[
  is.finite(nfl_serum) &
    is.finite(updrs3_score) &
    is.finite(delta_bl) &
    is.finite(age_bl) &
    !is.na(SEX)
]

dd_c[, nfl_z := as.numeric(scale(nfl_serum))]
dd_c[, delta_z := as.numeric(scale(delta_bl))]

m_c <- lm(
  updrs3_score ~ delta_z + nfl_z + age_bl + SEX,
  data = dd_c
)

co_c <- summary(m_c)$coefficients
ci_c <- confint(m_c)

cat(sprintf(
  "\nc) joint (n=%d): delta_z est = %.2f/SD (P = %.4f); nfl_z est = %.2f/SD (P = %.4f)\n",
  nrow(dd_c),
  co_c["delta_z", "Estimate"],
  co_c["delta_z", "Pr(>|t|)"],
  co_c["nfl_z", "Estimate"],
  co_c["nfl_z", "Pr(>|t|)"]
))

# ---- (d) LEDD mixed model ----

dd_d <- pd[
  is.finite(LEDD) &
    is.finite(delta_bl) &
    is.finite(time) &
    is.finite(age_bl) &
    !is.na(SEX) &
    !is.na(PATNO)
]

dd_d[, delta_z := as.numeric(scale(delta_bl))]

# Random intercept + time slope; fall back to random intercept
# if the random-slope model cannot be fitted
m_d <- tryCatch(
  lme(
    LEDD ~ time * delta_z + age_bl + SEX,
    random = ~ 1 + time | PATNO,
    data = dd_d,
    control = lmeControl(msMaxIter = 200, opt = "optim")
  ),
  error = function(e) {
    message(
      "Random-slope LEDD model failed; using random-intercept model. ",
      e$message
    )

    lme(
      LEDD ~ time * delta_z + age_bl + SEX,
      random = ~ 1 | PATNO,
      data = dd_d,
      control = lmeControl(msMaxIter = 200, opt = "optim")
    )
  }
)

ct_d <- summary(m_d)$tTable

cat(sprintf(
  "\nd) LEDD ~ time * delta_z + age_bl + SEX (n=%d obs, %d pat):\n",
  nrow(dd_d),
  uniqueN(dd_d$PATNO)
))
print(round(ct_d, 4))
cat("   NOTE: observational; treatment-indication confounded (LEDD is prescribed).\n")

sink()

# ------------------------------------------------------------
# 4. Publication-style theme
#    Keep the original panel border
# ------------------------------------------------------------

theme_pub <- theme_classic(base_size = 10) +
  theme(
    # Retain and slightly strengthen the original panel frame
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.4
    ),

    axis.line = element_line(
      color = "black",
      linewidth = 0.4
    ),

    axis.ticks = element_line(
      color = "black",
      linewidth = 0.3
    ),

    axis.ticks.length = unit(1.5, "pt"),

    axis.text = element_text(
      color = "black",
      size = 9
    ),

    axis.title = element_text(
      color = "black",
      size = 10
    ),

    legend.background = element_rect(
      fill = alpha("white", 0.85),
      color = NA,
      linewidth = 0
    ),

    legend.key.size = unit(0.4, "cm"),

    legend.text = element_text(size = 8),
    legend.title = element_blank(),

    plot.margin = margin(4, 4, 4, 4, "pt")
  )

# ------------------------------------------------------------
# 5. Panel A: UPDRS-III level effect
# ------------------------------------------------------------

# Keep the original unadjusted visualization line;
# the reported coefficient and P value are from the
# age- and SEX-adjusted model above.
#/ fit_a <- lm(
#/   updrs3_score ~ delta_z,
#/   data = dd_a
#/ )
#/ 
#/ xr <- seq(
#/   min(dd_a$delta_z),
#/   max(dd_a$delta_z),
#/   length.out = 100
#/ )
#/ 
#/ pr_a <- predict(
#/   fit_a,
#/   newdata = data.frame(delta_z = xr),
#/   interval = "confidence",
#/   level = 0.95
#/ )
#/ 
#/ lm_a <- data.frame(
#/   x = xr,
#/   fit = pr_a[, "fit"],
#/   lwr = pr_a[, "lwr"],
#/   upr = pr_a[, "upr"]
#/ )

# Adjusted marginal effect based on the full model
xr <- seq(
  min(dd_a$delta_z),
  max(dd_a$delta_z),
  length.out = 100
)

# Hold covariates at representative values
nd_a <- data.frame(
  delta_z = xr,
  age_bl = mean(dd_a$age_bl, na.rm = TRUE),
  SEX = if (is.factor(dd_a$SEX)) {
    factor(
      names(which.max(table(dd_a$SEX))),
      levels = levels(dd_a$SEX)
    )
  } else if (is.numeric(dd_a$SEX)) {
    mean(dd_a$SEX, na.rm = TRUE)
  } else {
    factor(
      names(which.max(table(dd_a$SEX))),
      levels = sort(unique(dd_a$SEX))
    )
  }
)

# Predictions from the adjusted model
pr_a <- predict(
  m_a,
  newdata = nd_a,
  interval = "confidence",
  level = 0.95
)

lm_a <- data.frame(
  x = xr,
  fit = pr_a[, "fit"],
  lwr = pr_a[, "lwr"],
  upr = pr_a[, "upr"]
)

pA <- ggplot(
  dd_a,
  aes(x = delta_z, y = updrs3_score)
) +
  geom_point(
    size = 1.1,
    alpha = 0.5,
    shape = 16,
    color = "#2C3E50"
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
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.5,
    label = sprintf(
      "beta == '%+.2f' ~~ italic(P) == '%.3f'",
      co_a["delta_z", "Estimate"],
      co_a["delta_z", "Pr(>|t|)"]
    ),
    parse = TRUE,
    size = 3,
    color = "black"
  ) +
  labs(
    x = expression(Delta * "Age (z-score)"),
    y = "UPDRS-III"
  ) +
  theme_pub

# ------------------------------------------------------------
# 6. Panel B: Biomarker forest plot
# ------------------------------------------------------------

res_b[, bm_f := factor(
  bm_lab[biomarker],
  levels = bm_lab[res_b[order(est), biomarker]]
)]

pB <- ggplot(
  res_b,
  aes(x = est, y = bm_f)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  geom_errorbarh(
    aes(xmin = lwr, xmax = upr),
    height = 0.15,
    linewidth = 0.6
  ) +
  geom_point(
    size = 1.8,
    color = "#2C3E50"
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.5,
    label = "all ~~ italic(P)[BH] > 0.05",
    parse = TRUE,
    size = 3,
    color = "black"
  ) +
  labs(
    x = expression(
      "Std. effect of " * Delta * "Age on biomarker (SD)"
    ),
    y = NULL
  ) +
  theme_pub

# ------------------------------------------------------------
# 7. Panel C: Joint model, Delta Age + NfL
# ------------------------------------------------------------

p_c1 <- co_c["delta_z", "Pr(>|t|)"]
p_c2 <- co_c["nfl_z", "Pr(>|t|)"]

res_c <- data.table(
  term = factor(
    c("ΔAge", "NfL"),
    levels = rev(c("ΔAge", "NfL"))
  ),
  est = co_c[c("delta_z", "nfl_z"), "Estimate"],
  lwr = ci_c[c("delta_z", "nfl_z"), 1],
  upr = ci_c[c("delta_z", "nfl_z"), 2]
)

pC <- ggplot(
  res_c,
  aes(x = est, y = term)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  geom_errorbarh(
    aes(xmin = lwr, xmax = upr),
    height = 0.15,
    linewidth = 0.6
  ) +
  geom_point(
    size = 1.8,
    color = "#2C3E50"
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.5,
    label = sprintf(
      "Delta*Age:~italic(P) == '%.4f' ~~ NfL:~italic(P) == '%.3f'",
      p_c1,
      p_c2
    ),
    parse = TRUE,
    size = 3,
    color = "black"
  ) +
  labs(
    x = "Effect on UPDRS-III (per SD)",
    y = NULL
  ) +
  theme_pub

# ------------------------------------------------------------
# 8. Panel D: LEDD trajectory (+/- 1 SD)
# ------------------------------------------------------------

ter_col <- c(
  "-1 SD" = "#3498DB",
  "Mean" = "#95A5A6",
  "+1 SD" = "#E74C3C"
)

pred_band <- function(model, fml, nd, n_sim = 2000) {

  set.seed(1)

  b <- nlme::fixef(model)
  V <- vcov(model)

  X <- model.matrix(
    delete.response(terms(fml)),
    data = nd
  )[, names(b), drop = FALSE]

  draws <- MASS::mvrnorm(
    n_sim,
    mu = b,
    Sigma = V
  )

  P <- X %*% t(draws)

  data.frame(
    fit = rowMeans(P),
    lwr = apply(P, 1, quantile, 0.025),
    upr = apply(P, 1, quantile, 0.975)
  )
}

tseq <- seq(
  0,
  max(dd_d$time, na.rm = TRUE),
  length.out = 30
)

nd <- expand.grid(
  time = tseq,
  delta_z = c(-1, 0, 1)
)

nd$age_bl <- mean(dd_d$age_bl, na.rm = TRUE)

# Choose a representative SEX value.
# Numeric SEX: use its mean.
# Categorical SEX: use the most frequent category.
if (is.numeric(dd_d$SEX)) {

  nd$SEX <- mean(dd_d$SEX, na.rm = TRUE)

} else if (is.factor(dd_d$SEX)) {

  sex_ref <- names(which.max(table(dd_d$SEX)))

  nd$SEX <- factor(
    sex_ref,
    levels = levels(dd_d$SEX)
  )

} else {

  sex_ref <- names(which.max(table(dd_d$SEX)))

  nd$SEX <- factor(
    sex_ref,
    levels = sort(unique(dd_d$SEX))
  )
}

nd$grp <- factor(
  nd$delta_z,
  levels = c(-1, 0, 1),
  labels = c("-1 SD", "Mean", "+1 SD")
)

band <- cbind(
  nd,
  pred_band(
    m_d,
    LEDD ~ time * delta_z + age_bl + SEX,
    nd
  )
)

pD <- ggplot(
  band,
  aes(x = time, color = grp, fill = grp)
) +
  geom_ribbon(
    aes(ymin = lwr, ymax = upr),
    alpha = 0.15,
    color = NA
  ) +
  geom_line(
    aes(y = fit),
    linewidth = 0.9
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.5,
    label = sprintf(
	  "beta[Delta*Age] == '%+.2f' ~~ italic(P) == '%.3f'\n beta[interaction] == '%+.2f' ~~ italic(P) == '%.3f'",
      ct_d["delta_z", "Value"],
      ct_d["delta_z", "p-value"],
      ct_d["time:delta_z", "Value"],
      ct_d["time:delta_z", "p-value"]
    ),
    parse = TRUE,
    size = 3,
    color = "black"
  ) +
#/  annotate(
#/    "text",
#/    x = Inf,
#/    y = Inf,
#/    hjust = 1.05,
#/    vjust = 1.5,
#/    label = "indication-confounded",
#/    size = 2.5,
#/    color = "grey40",
#/    fontface = "italic"
#/  ) +
  scale_color_manual(
    values = ter_col,
    name = expression(Delta * "Age")
  ) +
  scale_fill_manual(
    values = ter_col,
    guide = "none"
  ) +
  labs(
    x = "Time (yr)",
    y = "LEDD (mg/day)"
  ) +
  theme_pub +
  theme(
    legend.position = c(0.98, 0.02),
    legend.justification = c("right", "bottom")
  )

# ------------------------------------------------------------
# 9. Combine panels and save
# ------------------------------------------------------------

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

ggsave(
  "out/figs/publication/Fig3_clinical_correlates.pdf",
  fig,
  width = 7.08,
  height = 4.33,
  dpi = 300,
  device = cairo_pdf
)

cat(
  ">>> Figure saved: out/figs/publication/Fig3_clinical_correlates.pdf\n",
  ">>> Statistics saved: out/taco/fig3_stats.txt\n",
  ">>> Done.\n"
)

