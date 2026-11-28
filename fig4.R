# ============================================================
# Figure 4: Age acceleration is a stable trait; prognostic
#           signal concentrates in EOPD
#
# 3 panels (YuGene model; residual delta):
#   (A) delta trajectory (HC/EOPD/LOPD; mixed model)
#   (B) within-person delta deviation vs UPDRS-III
#   (C) D2 milestone forest: All PD vs EOPD-only
#
# Outputs:
#   out/figs/publication/Fig4_trait_prognostic.pdf
#   out/taco/fig4_stats.txt
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(data.table)
  library(nlme)
  library(survival)
  library(grid)
})

dir.create("out/figs/publication", recursive = TRUE, showWarnings = FALSE)
dir.create("out/taco", recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Helpers
# ----------------------------
as_num <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  suppressWarnings(as.numeric(x))
}

mode_value <- function(x) {
  z <- x[!is.na(x)]
  if (!length(z)) return(NA)
  names(which.max(table(z)))[1]
}

mode_sex <- function(x) {
  z <- x[!is.na(x)]
  if (!length(z)) return(NA)
  m <- mode_value(z)

  if (is.factor(x)) {
    factor(m, levels = levels(x), ordered = is.ordered(x))
  } else if (is.character(x)) {
    m
  } else {
    as_num(m)
  }
}

# Fixed-effect prediction band for an nlme::lme model.
# The interval reflects uncertainty in fixed effects, not
# subject-specific prediction uncertainty.
pred_band <- function(model, fml, nd, n_sim = 2000, seed = 1) {
  set.seed(seed)

  b <- nlme::fixef(model)
  V <- as.matrix(vcov(model))
  X <- model.matrix(delete.response(terms(fml)), data = nd)

  # Align columns explicitly to the fixed-effect coefficient order.
  X <- X[, names(b), drop = FALSE]

  draws <- MASS::mvrnorm(n_sim, mu = b, Sigma = V)
  P <- X %*% t(draws)

  data.frame(
    fit = rowMeans(P),
    lwr = apply(P, 1, quantile, probs = 0.025, na.rm = TRUE),
    upr = apply(P, 1, quantile, probs = 0.975, na.rm = TRUE)
  )
}

# ----------------------------
# Load data and calculate delta age
# ----------------------------
d <- as.data.table(readRDS("out/taco/tAge_raw_results.rds"))

required_cols <- c(
  "Group", "AgeGroup", "age_at_visit", "yugene_diff_EN_tAge",
  "PATNO", "EVENT_ID", "ageonset", "updrs3_score", "SEX",
  "moca", "LEDD", "hy"
)
missing_cols <- setdiff(required_cols, names(d))
if (length(missing_cols)) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

d[, PATNO := as.character(PATNO)]
d[, age_at_visit := as_num(age_at_visit)]
d[, yugene_diff_EN_tAge := as_num(yugene_diff_EN_tAge)]

# HC reference model: all available HC visits.
hc_fit_data <- d[
  Group == "HC" &
    is.finite(age_at_visit) &
    is.finite(yugene_diff_EN_tAge)
]

if (nrow(hc_fit_data) < 3L) {
  stop("Too few complete HC observations to fit the reference model.")
}

fit_hc <- lm(yugene_diff_EN_tAge ~ age_at_visit, data = hc_fit_data)

d[, delta := yugene_diff_EN_tAge -
      (coef(fit_hc)[1] + coef(fit_hc)[2] * age_at_visit)]

# Baseline information per participant.
# SEX is retained as SEX_bl to avoid overwriting visit-level SEX.
bl_info <- unique(
  d[EVENT_ID == "BL",
    .(
      PATNO,
      delta_bl = delta,
      age_bl = age_at_visit,
      SEX_bl = SEX
    )],
  by = "PATNO"
)

d <- merge(d, bl_info, by = "PATNO", all.x = TRUE)
d[, time := age_at_visit - age_bl]

# Use the existing AgeGroup classification directly.
d[, G := NA_character_]
d[Group == "HC", G := "HC"]
d[Group == "PD" & AgeGroup == "EOPD", G := "EP"]
d[Group == "PD" & AgeGroup == "LOPD", G := "LP"]

# All PD visits with a defined clinical onset group and follow-up time.
pd <- d[
  Group == "PD" &
    G %in% c("EP", "LP") &
    is.finite(time)
]

# ----------------------------
# Statistics
# ----------------------------
sink("out/taco/fig4_stats.txt", split = TRUE)

cat("=== Fig4 stats: stable trait / EP-concentrated prognosis (YuGene, residual) ===\n")
cat("\nHC reference model:\n")
print(summary(fit_hc))

# ---- (A) delta trajectory ----
dd_a <- d[
  G %in% c("HC", "EP", "LP") &
    is.finite(delta) &
    is.finite(time) &
    is.finite(age_bl) &
    !is.na(SEX_bl)
]
dd_a[, G := factor(G, levels = c("HC", "EP", "LP"))]
dd_a[, PATNO := factor(PATNO)]

# Try the prespecified random-intercept + random-slope model first.
m_a <- try(
  lme(
    delta ~ time * G + age_bl + SEX_bl,
    random = ~ 1 + time | PATNO,
    data = dd_a,
    na.action = na.omit,
    control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
  ),
  silent = TRUE
)

if (inherits(m_a, "try-error")) {
  message("Fig4 Panel A: random-slope model failed; using random-intercept model.")
  m_a <- lme(
    delta ~ time * G + age_bl + SEX_bl,
    random = ~ 1 | PATNO,
    data = dd_a,
    na.action = na.omit,
    control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
  )
  a_random_effect <- "(1|PATNO), fallback"
} else {
  a_random_effect <- "(1+time|PATNO)"
}

tt_a <- summary(m_a)$tTable
cat(sprintf(
  "\na) delta ~ time * G + age_bl + SEX_bl + %s [HC reference]:\n",
  a_random_effect
))
print(round(tt_a, 4))

p_time_ep <- if ("time:GEP" %in% rownames(tt_a)) {
  tt_a["time:GEP", "p-value"]
} else NA_real_
p_time_lp <- if ("time:GLP" %in% rownames(tt_a)) {
  tt_a["time:GLP", "p-value"]
} else NA_real_

cat(sprintf(
  "   Slope difference vs HC: EOPD P = %.3e; LOPD P = %.3e\n",
  p_time_ep, p_time_lp
))

# ---- (B) within-person / between-person decomposition ----
dd_b <- copy(pd[
  is.finite(updrs3_score) &
    is.finite(delta) &
    is.finite(time) &
    is.finite(age_bl) &
    !is.na(SEX_bl)
])

# Person-specific mean (between-person component) and deviation
# from that mean (within-person component).
dd_b[, delta_b := mean(delta, na.rm = TRUE), by = PATNO]
dd_b[, delta_w := delta - delta_b]

dd_b[, delta_b_z := as.numeric(scale(delta_b))]
dd_b[, delta_w_z := as.numeric(scale(delta_w))]

dd_b <- dd_b[
  is.finite(delta_b_z) &
    is.finite(delta_w_z)
]

if (nrow(dd_b) < 10L) {
  stop("Too few complete observations for the Panel B mixed model.")
}

dd_b[, PATNO := factor(PATNO)]

m_b <- lme(
  updrs3_score ~ delta_b_z + delta_w_z + time + age_bl + SEX_bl,
  random = ~ 1 | PATNO,
  data = dd_b,
  na.action = na.omit,
  control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
)

tt_b <- summary(m_b)$tTable
cat("\nb) updrs3_score ~ delta_b_z + delta_w_z + time + age_bl + SEX_bl + (1|PATNO):\n")
print(round(tt_b, 4))

cat(sprintf(
  "   Within-person: estimate = %.3f UPDRS-III points/SD, P = %.4g\n",
  tt_b["delta_w_z", "Value"], tt_b["delta_w_z", "p-value"]
))
cat(sprintf(
  "   Between-person: estimate = %.3f UPDRS-III points/SD, P = %.4g\n",
  tt_b["delta_b_z", "Value"], tt_b["delta_b_z", "p-value"]
))

# ---- (C) D2 milestone survival ----
u3_bl <- d[
  Group == "PD" & EVENT_ID == "BL" & is.finite(updrs3_score),
  .(PATNO, u3_bl = updrs3_score)
]
u3_bl <- unique(u3_bl, by = "PATNO")

pd <- merge(pd, u3_bl, by = "PATNO", all.x = TRUE)
pd[, u3_worsen := updrs3_score - u3_bl]

bl <- pd[EVENT_ID == "BL"]

build_ep <- function(base_p, ev_fun, ev_col) {
  base_p <- unique(as.character(base_p))
  fu <- pd[PATNO %in% base_p]

  cens <- fu[
    is.finite(time),
    .(cens = max(time, na.rm = TRUE)),
    by = PATNO
  ]

  ev_data <- fu[ev_fun(get(ev_col)) & is.finite(time)]
  ev <- ev_data[
    order(time),
    .(tev = min(time, na.rm = TRUE)),
    by = PATNO
  ]

  sp <- merge(data.table(PATNO = base_p), cens, by = "PATNO", all.x = TRUE)
  sp <- merge(sp, ev, by = "PATNO", all.x = TRUE)
  sp <- merge(sp, unique(fu[, .(PATNO, G)]), by = "PATNO", all.x = TRUE)
  sp <- merge(sp, bl_info, by = "PATNO", all.x = TRUE)

  sp[, t := ifelse(is.na(tev), cens, tev)]
  sp[, e := as.integer(!is.na(tev))]

  sp[
    is.finite(t) & t >= 0 &
      is.finite(delta_bl) &
      is.finite(age_bl) &
      !is.na(SEX_bl)
  ]
}

eps <- list(
  E1_u3_worsen10 = build_ep(
    bl[is.finite(updrs3_score)]$PATNO,
    function(x) !is.na(x) & x >= 10,
    "u3_worsen"
  ),
  E2_moca_lt26 = build_ep(
    bl[!is.na(moca) & as_num(moca) >= 26]$PATNO,
    function(x) !is.na(x) & as_num(x) < 26,
    "moca"
  ),
  E3_ledd_init = build_ep(
    bl[!is.na(LEDD) & as_num(LEDD) == 0]$PATNO,
    function(x) !is.na(x) & as_num(x) > 0,
    "LEDD"
  ),
  E4_hy_ge3 = build_ep(
    bl[!is.na(hy) & as_num(hy) < 3]$PATNO,
    function(x) !is.na(x) & as_num(x) >= 3,
    "hy"
  )
)

res_list <- lapply(names(eps), function(nm) {
  sp <- copy(eps[[nm]])
  out <- list()

  # Standardize baseline delta within each endpoint analysis set,
  # matching the endpoint-specific analysis definition.
  sp[, delta_bl_z := as.numeric(scale(delta_bl))]
  sp <- sp[is.finite(delta_bl_z)]

  if (sum(sp$e) >= 10L) {
    m_all <- coxph(
      Surv(t, e) ~ delta_bl_z + age_bl + SEX_bl,
      data = sp
    )
    s_all <- summary(m_all)
    hr_all <- s_all$conf.int["delta_bl_z", ]

    out[[length(out) + 1L]] <- data.table(
      scope = "All PD",
      endpoint = nm,
      n = nrow(sp),
      events = sum(sp$e),
      hr = unname(hr_all["exp(coef)"]),
      lwr = unname(hr_all["lower .95"]),
      upr = unname(hr_all["upper .95"]),
      p = unname(s_all$coefficients["delta_bl_z", "Pr(>|z|)"])
    )
  }

  spe <- sp[G == "EP"]
  if (sum(spe$e) >= 10L) {
    m_ep <- coxph(
      Surv(t, e) ~ delta_bl_z + age_bl + SEX_bl,
      data = spe
    )
    s_ep <- summary(m_ep)
    hr_ep <- s_ep$conf.int["delta_bl_z", ]

    out[[length(out) + 1L]] <- data.table(
      scope = "EOPD-only",
      endpoint = nm,
      n = nrow(spe),
      events = sum(spe$e),
      hr = unname(hr_ep["exp(coef)"]),
      lwr = unname(hr_ep["lower .95"]),
      upr = unname(hr_ep["upper .95"]),
      p = unname(s_ep$coefficients["delta_bl_z", "Pr(>|z|)"])
    )
  }

  if (length(out)) rbindlist(out) else NULL
})

res_c <- rbindlist(res_list, fill = TRUE)

cat("\nc) Milestone survival (Cox: delta_bl_z + age_bl + SEX_bl):\n")
if (nrow(res_c)) {
  print(res_c[order(endpoint, scope)])
} else {
  cat("No endpoint analysis met the minimum event-count criterion.\n")
}
cat("   EOPD-only rows are exploratory (hypothesis-generating).\n")

sink()

# ----------------------------
# Publication theme and colors
# ----------------------------
theme_pub <- theme_classic(base_size = 10) +
  theme(
    panel.border = element_rect(
      color = "black", fill = NA, linewidth = 0.6
    ),
    # The panel border supplies the left and bottom edges.
    axis.line = element_blank(),
    axis.ticks = element_line(color = "black", linewidth = 0.4),
    axis.ticks.length = unit(1.5, "pt"),
    axis.text = element_text(color = "black", size = 9),
    axis.title = element_text(color = "black", size = 10),
    legend.background = element_rect(
      fill = scales::alpha("white", 0.85),
      color = NA, linewidth = 0
    ),
    legend.key.size = unit(0.4, "cm"),
    legend.text = element_text(size = 8),
    legend.title = element_blank(),
    plot.margin = margin(4, 4, 4, 4, "pt")
  )

grp_col <- c(
  "HC" = "#A0A0A0",
  "EP" = "#D55E00",
  "LP" = "#E69F00"
)

# ----------------------------
# Panel A: delta trajectory
# ----------------------------
tmax <- max(dd_a$time, na.rm = TRUE)
tseq <- seq(0, tmax, length.out = 100)

nd_a <- expand.grid(
  time = tseq,
  G = c("HC", "EP", "LP"),
  age_bl = mean(dd_a$age_bl, na.rm = TRUE),
  KEEP.OUT.ATTRS = FALSE
)
nd_a$G <- factor(nd_a$G, levels = c("HC", "EP", "LP"))
nd_a$SEX_bl <- mode_sex(dd_a$SEX_bl)

band_a <- cbind(
  nd_a,
  pred_band(
    m_a,
    delta ~ time * G + age_bl + SEX_bl,
    nd_a
  )
)

obs_a <- dd_a[, .(mean_delta = mean(delta, na.rm = TRUE)),
              by = .(time, G)]


pA <- ggplot(band_a, aes(x = time, color = G, fill = G)) +
  geom_ribbon(
    aes(ymin = lwr, ymax = upr),
    alpha = 0.14, color = NA
  ) +
  geom_line(aes(y = fit), linewidth = 0.85) +
  geom_point(
    data = obs_a,
    aes(x = time, y = mean_delta, color = G),
    size = 1.0, alpha = 0.65,
    inherit.aes = FALSE
  ) +
  geom_hline(
    yintercept = 0, linetype = "dashed",
    linewidth = 0.35, color = "grey45"
  ) +
  annotate(
    "text",
    x = -Inf, y = Inf,
    hjust = -0.05, vjust = 1.5,
    label = sprintf(
      "'EOPD:'~italic(P)==%.2e~~'LOPD:'~italic(P)==%.2e",
      p_time_ep, p_time_lp
    ),
    parse = TRUE,
    size = 2.8, color = "black"
  ) +
  scale_color_manual(
    values = grp_col,
    breaks = c("HC", "EP", "LP"),
    labels = c("HC", "EOPD", "LOPD")
  ) +
  scale_fill_manual(values = grp_col, guide = "none") +
  labs(
    x = "Time from baseline (yr)",
    y = expression(Delta * "Age (yr)")
  ) +
  theme_pub +
  theme(
    legend.position = c(0.02, 0.02),
    legend.justification = c("left", "bottom")
  )

# ----------------------------
# Panel B: within-person association
# Plot adjusted fixed-effect predictions from m_b.
# Raw observations are retained as background points.
# ----------------------------
xr_b <- seq(
  min(dd_b$delta_w_z, na.rm = TRUE),
  max(dd_b$delta_w_z, na.rm = TRUE),
  length.out = 100
)

nd_b <- data.frame(
  delta_b_z = 0,
  delta_w_z = xr_b,
  time = mean(dd_b$time, na.rm = TRUE),
  age_bl = mean(dd_b$age_bl, na.rm = TRUE)
)
nd_b$SEX_bl <- mode_sex(dd_b$SEX_bl)

band_b <- cbind(
  nd_b,
  pred_band(
    m_b,
    updrs3_score ~ delta_b_z + delta_w_z + time + age_bl + SEX_bl,
    nd_b
  )
)

pB <- ggplot(dd_b, aes(x = delta_w_z, y = updrs3_score)) +
  geom_point(
    size = 1.0, alpha = 0.30,
    shape = 16, color = "#4D4D4D"
  ) +
  geom_ribbon(
    data = band_b,
    aes(x = delta_w_z, ymin = lwr, ymax = upr),
    alpha = 0.13, fill = "grey45",
    inherit.aes = FALSE
  ) +
  geom_line(
    data = band_b,
    aes(x = delta_w_z, y = fit),
    color = "black", linewidth = 0.85,
    inherit.aes = FALSE
  ) +
  annotate(
    "text",
    x = -Inf, y = Inf,
    hjust = -0.05, vjust = 1.5,
    label = sprintf(
      "'Within-person:'~italic(P)==%.3g~~'Between-person:'~italic(P)==%.3g",
      tt_b["delta_w_z", "p-value"],
      tt_b["delta_b_z", "p-value"]
    ),
    parse = TRUE,
    size = 2.8, color = "black"
  ) +
  labs(
    x = expression("Within-person " * Delta * "Age deviation (z)"),
    y = "UPDRS-III"
  ) +
  theme_pub

# ----------------------------
# Panel C: D2 milestone forest plot
# ----------------------------
ep_lab <- c(
  E1_u3_worsen10 = "UPDRS-III increase >= 10",
  E2_moca_lt26 = "MoCA < 26",
  E3_ledd_init = "LEDD initiation",
  E4_hy_ge3 = "H&Y >= 3"
)

if (nrow(res_c)) {
  res_c[, ep := factor(
    ep_lab[endpoint],
    levels = rev(unname(ep_lab))
  )]
  res_c[, scope := factor(
    scope,
    levels = c("All PD", "EOPD-only")
  )]
  res_c[, star := fifelse(p < 0.05, "*", "")]

  pC <- ggplot(
    res_c,
    aes(x = hr, y = ep, color = scope, shape = scope)
  ) +
    geom_vline(
      xintercept = 1, linetype = "dashed",
      linewidth = 0.35, color = "grey45"
    ) +

    geom_errorbarh(aes(xmin = lwr, xmax = upr),
                 position = position_dodge(width = 0.58), height = 0.18,
                 linewidth = 0.4) +
    geom_point(
      position = position_dodge(width = 0.58),
      size = 2.0
    ) +
    geom_text(
      aes(label = star),
      position = position_dodge(width = 0.58),
      hjust = -0.75, size = 3.0,
      show.legend = FALSE
    ) +
    scale_x_log10() +
    scale_color_manual(
      values = c("All PD" = "#4D4D4D", "EOPD-only" = "#D55E00")
    ) +
    scale_shape_manual(
      values = c("All PD" = 16, "EOPD-only" = 17)
    ) +
#/    annotate(
#/      "text",
#/      x = Inf, y = -Inf,
#/      hjust = 1.05, vjust = -0.55,
#/      label = "EOPD-only: hypothesis-generating",
#/      size = 2.5, color = "grey40",
#/      fontface = "italic"
#/    ) +
    labs(
      #x = "HR per SD increase in baseline Delta Age (log scale)",
	  x = expression("HR per SD increase in baseline " * Delta * "Age (log scale)"),
      y = NULL,
      color = NULL,
      shape = NULL
    ) +
    theme_pub +
    theme(
      legend.position = c(0.98, 0.02),
      legend.justification = c("right", "bottom")
    )
} else {
  pC <- ggplot() +
    annotate(
      "text", x = 0, y = 0,
      label = "No endpoint met the minimum event-count criterion"
    ) +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(
      panel.border = element_rect(
        color = "black", fill = NA, linewidth = 0.6
      )
    )
}

# ----------------------------
# Assemble and save
# ----------------------------
fig <- (pA | pB) / free(pC, side = "l")+
  plot_layout(heights = c(1, 1.1)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      face = "bold", size = 10,
      hjust = 0, vjust = 1
    )
  )

ggsave(
  "out/figs/publication/Fig4_trait_prognostic.pdf",
  fig,
  width = 7.08, height = 4.8,
  dpi = 300, device = cairo_pdf
)

cat(
  ">>> Figure saved: out/figs/publication/Fig4_trait_prognostic.pdf\n",
  ">>> Statistics saved: out/taco/fig4_stats.txt\n",
  ">>> Done.\n"
)
