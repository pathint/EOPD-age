library(data.table)
library(ggplot2)
library(patchwork)
library(grid)

# ============================================================
# 1. Parameters
# ============================================================

input_file <- "out/taco/tAge_raw_results.rds"

out_dir <- "out/figs/publication"
stat_dir <- file.path(out_dir, "statistics")

dir.create(stat_dir, recursive = TRUE, showWarnings = FALSE)

# Column names
age_col   <- "age_at_visit"
tage_col  <- "yugene_diff_EN_tAge"
group_col <- "Group"
agegroup_col <- "AgeGroup"
id_col    <- "PATNO"
visit_col <- "EVENT_ID"

# Plot colors
plot_cols <- c(
  HC   = "grey55",
  EOPD = "#D55E00",
  LOPD = "#E69F00",
  EC   = "#009E73",
  LC   = "#56B4E9"
)

# ============================================================
# 2. Read and prepare data
# ============================================================

raw <- as.data.table(readRDS(input_file))

required_cols <- c(
  age_col, tage_col, group_col,
  agegroup_col, id_col, visit_col
)

missing_cols <- setdiff(required_cols, names(raw))

if (length(missing_cols) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

# Keep only valid observations
raw[, Group := as.character(get(group_col))]
raw[, AgeGroup := as.character(get(agegroup_col))]

raw <- raw[
  Group %in% c("HC", "PD") &
    AgeGroup %in% c("EC", "LC", "EOPD", "LOPD") &
    is.finite(get(age_col)) &
    is.finite(get(tage_col))
]

raw$Group3 <- with(raw, ifelse(Group == "HC", "HC", AgeGroup))

# Check group composition
cat("\nGroup composition:\n")
print(raw[, .N, by = .(Group, AgeGroup)][order(Group, AgeGroup)])

# ============================================================
# 3. Fit reference model using all HC samples
# ============================================================

hc <- raw[Group == "HC"]

if (nrow(hc) < 3 || uniqueN(hc[[age_col]]) < 2) {
  stop("Insufficient HC observations for linear regression.")
}

hc_fit <- lm(
  as.formula(paste(tage_col, "~", age_col)),
  data = hc
)


cat("\nHC reference model:\n")
print(summary(hc_fit))

# ============================================================
# 4. Calculate residual age (Delta Age)
# ============================================================

raw[, predicted_tAge := predict(
  hc_fit,
  newdata = .SD
)]

raw[, delta_res := get(tage_col) - predicted_tAge]

# Save the data with predicted tAge and Delta Age
saveRDS(
  raw,
  file.path(out_dir, "tAge_raw_with_deltaAge.rds")
)

# Also save as CSV
fwrite(
  raw,
  file.path(out_dir, "tAge_raw_with_deltaAge.csv")
)

# ============================================================
# 5. Regression function for Panel A
# ============================================================

fit_lm <- function(d, group) {

  if (nrow(d) < 3 || uniqueN(d[[age_col]]) < 2) {
    warning("Insufficient data for regression: ", group)
    return(NULL)
  }

  fit <- lm(
    as.formula(paste(tage_col, "~", age_col)),
    data = d
  )

  sm <- summary(fit)
  cf <- coef(sm)
  ci <- confint(fit)

  stat <- data.table(
    Group = group,
    n_samples = nrow(d),
    n_subjects = uniqueN(d[[id_col]]),

    intercept = unname(coef(fit)[1]),
    intercept_SE = cf[1, "Std. Error"],
    intercept_CI_low = ci[1, 1],
    intercept_CI_high = ci[1, 2],
    intercept_P = cf[1, "Pr(>|t|)"],

    slope = unname(coef(fit)[2]),
    slope_SE = cf[2, "Std. Error"],
    slope_CI_low = ci[2, 1],
    slope_CI_high = ci[2, 2],
    slope_P = cf[2, "Pr(>|t|)"],

    R2 = sm$r.squared,
    adjusted_R2 = sm$adj.r.squared,
    model_P = pf(
      sm$fstatistic[1],
      sm$fstatistic[2],
      sm$fstatistic[3],
      lower.tail = FALSE
    )
  )

  pred_x <- data.table(
    age_at_visit = seq(
      min(d[[age_col]]),
      max(d[[age_col]]),
      length.out = 200
    )
  )

  setnames(pred_x, "age_at_visit", age_col)

  pred <- as.data.table(
    predict(
      fit,
      newdata = pred_x,
      interval = "confidence",
      level = 0.95
    )
  )

  pred[, age_at_visit := pred_x[[age_col]]]
  pred[, Group := group]

  list(
    stat = stat,
    pred = pred
  )
}

# ============================================================
# 6. Panel A regression
#
# HC: all HC samples
# EOPD: PD samples with AgeGroup == EOPD
# LOPD: PD samples with AgeGroup == LOPD
# ============================================================

panelA_groups <- list(
  HC = raw[Group == "HC"],
  EOPD = raw[Group == "PD" & AgeGroup == "EOPD"],
  LOPD = raw[Group == "PD" & AgeGroup == "LOPD"]
)

lm_res <- lapply(
  names(panelA_groups),
  function(g) fit_lm(panelA_groups[[g]], g)
)

names(lm_res) <- names(panelA_groups)

lm_res <- Filter(Negate(is.null), lm_res)

lm_stats <- rbindlist(
  lapply(lm_res, `[[`, "stat"),
  fill = TRUE
)

lm_pred <- rbindlist(
  lapply(lm_res, `[[`, "pred"),
  fill = TRUE
)

fwrite(
  lm_stats,
  file.path(stat_dir, "tAge_lm_statistics.csv")
)

# ============================================================
# 7. Panel A plot
# ============================================================

plotA_data <- rbindlist(
  list(
    copy(panelA_groups$HC)[, PlotGroup := "HC"],
    copy(panelA_groups$EOPD)[, PlotGroup := "EOPD"],
    copy(panelA_groups$LOPD)[, PlotGroup := "LOPD"]
  ),
  fill = TRUE
)

plotA_data[, PlotGroup := factor(
  PlotGroup,
  levels = c("HC", "EOPD", "LOPD")
)]

lm_pred[, PlotGroup := factor(
  Group,
  levels = c("HC", "EOPD", "LOPD")
)]


# Arrow position: from HC regression line to EOPD regression line

arrow_x <- min(
  panelA_groups$HC$age_at_visit,
  na.rm = TRUE
)

hc_arrow_fit <- lm(
  yugene_diff_EN_tAge ~ age_at_visit,
  data = panelA_groups$HC
)

eopd_arrow_fit <- lm(
  yugene_diff_EN_tAge ~ age_at_visit,
  data = panelA_groups$EOPD
)

arrow_y0 <- predict(
  hc_arrow_fit,
  newdata = data.frame(age_at_visit = arrow_x)
)

arrow_y1 <- predict(
  eopd_arrow_fit,
  newdata = data.frame(age_at_visit = arrow_x)
)

pA <- ggplot(
  plotA_data,
  aes(
    x = .data[[age_col]],
    y = .data[[tage_col]],
    color = PlotGroup
  )
) +

  geom_point(
    size = 1.1,
    alpha = 0.65
  ) +

  geom_ribbon(
    data = lm_pred,
    aes(
      x = age_at_visit,
      ymin = lwr,
      ymax = upr,
      fill = PlotGroup
    ),
    inherit.aes = FALSE,
    alpha = 0.13
  ) +

  geom_line(
    data = lm_pred,
    aes(
      x = age_at_visit,
      y = fit,
      color = PlotGroup
    ),
    inherit.aes = FALSE,
    linewidth = 0.9
  ) +

  annotate(
    "segment",
    x = arrow_x,
    xend = arrow_x,
    y = arrow_y0,
    yend = arrow_y1 + 1.0,
    #color = plot_cols["EOPD"],
	color = "black",
    linewidth = 0.8,
    arrow = grid::arrow(
      type = "closed",
      length = unit(0.08, "inches")
    )
  ) + 

  scale_color_manual(
    values = plot_cols[c("HC", "EOPD", "LOPD")]
  ) +

  scale_fill_manual(
    values = plot_cols[c("HC", "EOPD", "LOPD")]
  ) +

  coord_cartesian(clip = "off") +
  #/coord_cartesian(
  #/  xlim = c(
  #/    x_min - 0.07 * x_range,
  #/    x_max + 0.02 * x_range
  #/  )
  #/) +

  labs(
    x = "Age at visit",
    y = "tAge",
    color = NULL,
    fill = NULL
  ) +

  theme_classic(base_size = 10) +

  theme(
    legend.position = "top",
    legend.title = element_blank(),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9),
    legend.text = element_text(size = 9),
    plot.margin = margin(5, 8, 5, 5)
  )

# ============================================================
# 8. Panel B: Delta Age distributions
#
# Display:
#   HC   : all healthy controls
#   EC   : HC subjects in EC subgroup
#   EOPD : PD with AgeGroup == EOPD
#   LOPD : PD with AgeGroup == LOPD
#
# LC is retained in statistical analysis but not displayed.
# ============================================================

# Construct plotting data
plotB_data <- rbindlist(
  list(
    copy(raw[Group == "HC"])[, PlotGroup := "HC"],
    copy(raw[Group == "HC" & AgeGroup == "EC"])[, PlotGroup := "EC"],
    copy(raw[Group == "PD" & AgeGroup == "EOPD"])[, PlotGroup := "EOPD"],
    copy(raw[Group == "PD" & AgeGroup == "LOPD"])[, PlotGroup := "LOPD"]
  ),
  fill = TRUE
)

plotB_data <- plotB_data[
  is.finite(delta_res)
]

plotB_data[, PlotGroup := factor(
  PlotGroup,
  levels = c("HC", "EC", "EOPD", "LOPD")
)]

# Group colors
panelB_cols <- c(
  HC   = "grey65",
  EC   = "#009E73",
  EOPD = "#D55E00",
  LOPD = "#E69F00"
)

# Normal distribution curves
normal_curves <- plotB_data[
  ,
  {
    mu <- mean(delta_res)
    sigma <- sd(delta_res)

    if (!is.finite(sigma) || sigma <= 0) {
      .(x = numeric(), density = numeric())
    } else {
      x <- seq(
        min(delta_res),
        max(delta_res),
        length.out = 200
      )

      .(
        x = x,
        density = dnorm(x, mean = mu, sd = sigma)
      )
    }
  },
  by = PlotGroup
]

# Mean positions
mean_positions <- plotB_data[
  ,
  .(mean_delta = mean(delta_res)),
  by = PlotGroup
]

# Keep an identical factor order across all Panel B layers:
# top row = HC, EC; bottom row = EOPD, LOPD.
panelB_levels <- c("HC", "EC", "EOPD", "LOPD")
plotB_data[, PlotGroup := factor(as.character(PlotGroup), levels = panelB_levels)]
normal_curves[, PlotGroup := factor(as.character(PlotGroup), levels = panelB_levels)]
mean_positions[, PlotGroup := factor(as.character(PlotGroup), levels = panelB_levels)]

# EOPD arrow: from zero to the EOPD mean, positioned above its normal curve
eopd_curve <- normal_curves[PlotGroup == "EOPD", density]
eopd_mean  <- mean_positions[PlotGroup == "EOPD", mean_delta]

if (length(eopd_curve) > 0 && length(eopd_mean) == 1) {
  eopd_arrow_data <- data.table(
    PlotGroup = factor("EOPD", levels = panelB_levels),
    mean_delta = eopd_mean,
    curve_max = max(eopd_curve, na.rm = TRUE)
  )
  eopd_arrow_data[, `:=`(
    y_arrow = curve_max * 1.07,
    y_expand = curve_max * 1.18
  )]
} else {
  eopd_arrow_data <- data.table(
    PlotGroup = character(),
    mean_delta = numeric(),
    curve_max = numeric(),
    y_arrow = numeric(),
    y_expand = numeric()
  )
}

# Plot
pB <- ggplot(
  plotB_data,
  aes(x = delta_res)
) +

  # Group-colored histogram
  geom_histogram(
    aes(
      y = after_stat(density),
      fill = PlotGroup
    ),
    bins = 25,
    color = "white",
    linewidth = 0.25,
    alpha = 0.75
  ) +

  # Normal distribution curve: black
  geom_line(
    data = normal_curves,
    aes(
      x = x,
      y = density
    ),
    color = "black",
    linewidth = 0.55,
    inherit.aes = FALSE
  ) +

  # Mean: solid vertical black line
  geom_vline(
    data = mean_positions,
    aes(xintercept = mean_delta),
    color = "black",
    linetype = "solid",
    linewidth = 0.65,
    inherit.aes = FALSE
  ) +

  # Zero reference
  geom_vline(
    xintercept = 0,
    color = "grey40",
    linetype = "dashed",
    linewidth = 0.5
  ) +

  # Add a horizontal arrow only in the EOPD facet
  geom_blank(
    data = eopd_arrow_data,
    aes(x = 0, y = y_expand),
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = eopd_arrow_data,
    aes(
      x = 0,
      xend = mean_delta,
      y = y_arrow + 0.008,
      yend = y_arrow + 0.008
    ),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.65,
    arrow = grid::arrow(
      type = "closed",
      length = unit(0.08, "inches")
    )
  ) +

  facet_wrap(
    ~ PlotGroup,
    ncol = 2,
    scales = "free",
    as.table = TRUE,
    dir = "h",
    drop = FALSE
  ) +

  scale_fill_manual(
    values = panelB_cols,
    drop = FALSE
  ) +

  labs(
    x = expression(Delta * "Age"),
    y = "Density"
  ) +

  theme_classic(base_size = 10) +

  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      size = 10,
      face = "bold"
    ),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9),
    panel.spacing = unit(1.2, "lines"),
    plot.margin = margin(5, 8, 5, 5)
  )

# ============================================================
# 9. Delta Age descriptive statistics
# ============================================================

describe_delta <- function(d, analysis_name) {

  d[,
    .(
      n_samples = .N,
      n_subjects = uniqueN(get(id_col)),

      mean = mean(delta_res),
      sd = sd(delta_res),

      median = median(delta_res),
      IQR = IQR(delta_res),

      min = min(delta_res),
      max = max(delta_res)
    ),
    by = AgeGroup
  ][
    ,
    analysis := analysis_name
  ]
}

describe_delta_g3 <- function(d, analysis_name) {

  d[,
    .(
      n_samples = .N,
      n_subjects = uniqueN(get(id_col)),

      mean = mean(delta_res),
      sd = sd(delta_res),

      median = median(delta_res),
      IQR = IQR(delta_res),

      min = min(delta_res),
      max = max(delta_res)
    ),
    by = Group3
  ][,analysis := analysis_name]
}

# ============================================================
# 10. Group comparisons
#
# All visits and BL visits are analyzed separately.
# ============================================================

compare_groups <- function(d, analysis_name) {

  groups <- c("EC", "LC", "EOPD", "LOPD")

  d <- d[AgeGroup %in% groups & is.finite(delta_res)]

  d[, AgeGroup := factor(AgeGroup,levels = groups)]

  # Ensure all four groups are represented
  group_n <- d[, .N, by = AgeGroup]

  if (nrow(group_n) != 4 || any(group_n$N < 2)) {
    stop(
      "Each AgeGroup must have at least two observations for ",
      analysis_name
    )
  }

  # Omnibus tests
  welch <- oneway.test(
    delta_res ~ AgeGroup,
    data = d,
    var.equal = FALSE
  )

  kw <- kruskal.test(delta_res ~ AgeGroup,data = d)

  omnibus <- data.table(
    analysis = analysis_name,
    n_samples = nrow(d),
    n_subjects = uniqueN(d[[id_col]]),

    Welch_F = unname(welch$statistic),
    Welch_df1 = unname(welch$parameter[1]),
    Welch_df2 = unname(welch$parameter[2]),
    Welch_P = welch$p.value,

    Kruskal_chisq = unname(kw$statistic),
    Kruskal_df = unname(kw$parameter),
    Kruskal_P = kw$p.value
  )

  # Pairwise comparisons
  pairs <- combn(groups, 2, simplify = FALSE)

  pairwise <- rbindlist(
    lapply(pairs, function(pair) {

      g1 <- pair[1]
      g2 <- pair[2]

      d1 <- d[AgeGroup == g1]
      d2 <- d[AgeGroup == g2]

      v1 <- d1$delta_res
      v2 <- d2$delta_res

      tt <- t.test(v1, v2, var.equal = FALSE)

      wt <- wilcox.test(
        v1,
        v2,
        exact = FALSE
      )

      data.table(
        analysis = analysis_name,

        group1 = g1,
        group2 = g2,

        n_samples_1 = length(v1),
        n_samples_2 = length(v2),

        n_subjects_1 = uniqueN(d1[[id_col]]),
        n_subjects_2 = uniqueN(d2[[id_col]]),

        mean_1 = mean(v1),
        mean_2 = mean(v2),
        mean_diff = mean(v1) - mean(v2),

        mean_diff_CI_low = tt$conf.int[1],
        mean_diff_CI_high = tt$conf.int[2],

        median_1 = median(v1),
        median_2 = median(v2),
        median_diff = median(v1) - median(v2),

        Welch_t = unname(tt$statistic),
        Welch_P = tt$p.value,

        Wilcoxon_W = unname(wt$statistic),
        Wilcoxon_P = wt$p.value
      )
    }),
    fill = TRUE
  )

  pairwise[
    ,
    Welch_P_Holm := p.adjust(Welch_P, method = "holm")
  ]

  pairwise[
    ,
    Wilcoxon_P_Holm := p.adjust(Wilcoxon_P, method = "holm")
  ]

  list(
    omnibus = omnibus,
    pairwise = pairwise
  )
}

compare_groups_g3 <- function(d, analysis_name) {

  groups <- c("HC", "EOPD", "LOPD")

  d <- d[Group3 %in% groups & is.finite(delta_res)]

  d[, Group3 := factor(Group3,levels = groups)]

  # Omnibus tests
  welch <- oneway.test(
    delta_res ~ Group3,
    data = d,
    var.equal = FALSE
  )

  kw <- kruskal.test(delta_res ~ Group3, data = d)

  omnibus <- data.table(
    analysis = analysis_name,
    n_samples = nrow(d),
    n_subjects = uniqueN(d[[id_col]]),

    Welch_F = unname(welch$statistic),
    Welch_df1 = unname(welch$parameter[1]),
    Welch_df2 = unname(welch$parameter[2]),
    Welch_P = welch$p.value,

    Kruskal_chisq = unname(kw$statistic),
    Kruskal_df = unname(kw$parameter),
    Kruskal_P = kw$p.value
  )

  # Pairwise comparisons
  pairs <- combn(groups, 2, simplify = FALSE)

  pairwise <- rbindlist(
    lapply(pairs, function(pair) {

      g1 <- pair[1]
      g2 <- pair[2]

      d1 <- d[Group3 == g1]
      d2 <- d[Group3 == g2]

      v1 <- d1$delta_res
      v2 <- d2$delta_res

      tt <- t.test(v1, v2, var.equal = FALSE)

      wt <- wilcox.test(
        v1,
        v2,
        exact = FALSE
      )

      data.table(
        analysis = analysis_name,

        group1 = g1,
        group2 = g2,

        n_samples_1 = length(v1),
        n_samples_2 = length(v2),

        n_subjects_1 = uniqueN(d1[[id_col]]),
        n_subjects_2 = uniqueN(d2[[id_col]]),

        mean_1 = mean(v1),
        mean_2 = mean(v2),
        mean_diff = mean(v1) - mean(v2),

        mean_diff_CI_low = tt$conf.int[1],
        mean_diff_CI_high = tt$conf.int[2],

        median_1 = median(v1),
        median_2 = median(v2),
        median_diff = median(v1) - median(v2),

        Welch_t = unname(tt$statistic),
        Welch_P = tt$p.value,

        Wilcoxon_W = unname(wt$statistic),
        Wilcoxon_P = wt$p.value
      )
    }),
    fill = TRUE
  )

  pairwise[
    ,
    Welch_P_Holm := p.adjust(Welch_P, method = "holm")
  ]

  pairwise[
    ,
    Wilcoxon_P_Holm := p.adjust(Wilcoxon_P, method = "holm")
  ]

  list(
    omnibus = omnibus,
    pairwise = pairwise
  )
}
# ============================================================
# 11. Analysis 1: all visits
# ============================================================

res_all <- compare_groups(
  raw,
  analysis_name = "All_visits"
)

desc_all <- describe_delta(
  raw,
  analysis_name = "All_visits"
)

res_all_g3 <- compare_groups_g3(
  raw,
  analysis_name = "All_visits"
)

desc_all_g3 <- describe_delta_g3(
  raw,
  analysis_name = "All_visits"
)
# ============================================================
# 12. Analysis 2: baseline visits only
# ============================================================

bl <- raw[EVENT_ID == "BL"]

res_bl <- compare_groups(
  bl,
  analysis_name = "BL_only")

desc_bl <- describe_delta(
  bl,
  analysis_name = "BL_only")

res_bl_g3 <- compare_groups_g3(
  bl,
  analysis_name = "BL_only")

desc_bl_g3 <- describe_delta_g3(
  bl,
  analysis_name = "BL_only")

# ============================================================
# 13. Combine and save statistics
# ============================================================

delta_desc <- rbindlist(
  list(desc_all, desc_bl),
  fill = TRUE
)

delta_desc_g3 <- rbindlist(
  list(desc_all_g3, desc_bl_g3),
  fill = TRUE
)

omnibus_stats <- rbindlist(
  list(
    res_all$omnibus,
    res_bl$omnibus
  ),
  fill = TRUE
)
omnibus_stats_g3 <- rbindlist(
  list(
    res_all_g3$omnibus,
    res_bl_g3$omnibus
  ),
  fill = TRUE
)

pairwise_stats <- rbindlist(
  list(
    res_all$pairwise,
    res_bl$pairwise,
    res_all_g3$pairwise,
    res_bl_g3$pairwise
  ),
  fill = TRUE
)

pairwise_stats_g3 <- rbindlist(
  list(
    res_all_g3$pairwise,
    res_bl_g3$pairwise
  ),
  fill = TRUE
)

fwrite(
  delta_desc,
  file.path(stat_dir, "deltaAge_descriptive_statistics.csv")
)

fwrite(
  delta_desc_g3,
  file.path(stat_dir, "deltaAge_descriptive_statistics_g3.csv")
)

fwrite(
  omnibus_stats,
  file.path(stat_dir, "deltaAge_omnibus_tests.csv")
)

fwrite(
  omnibus_stats_g3,
  file.path(stat_dir, "deltaAge_omnibus_tests_g3.csv")
)

fwrite(
  pairwise_stats,
  file.path(stat_dir, "deltaAge_pairwise_tests.csv")
)

fwrite(
  pairwise_stats_g3,
  file.path(stat_dir, "deltaAge_pairwise_tests_g3.csv")
)

# ============================================================
# 14. Save HC reference model statistics
# ============================================================

hc_sm <- summary(hc_fit)
hc_cf <- coef(hc_sm)
hc_ci <- confint(hc_fit)

hc_model_stats <- data.table(
  n_samples = nrow(hc),
  n_subjects = uniqueN(hc[[id_col]]),

  intercept = unname(coef(hc_fit)[1]),
  intercept_SE = hc_cf[1, "Std. Error"],
  intercept_CI_low = hc_ci[1, 1],
  intercept_CI_high = hc_ci[1, 2],
  intercept_P = hc_cf[1, "Pr(>|t|)"],

  slope = unname(coef(hc_fit)[2]),
  slope_SE = hc_cf[2, "Std. Error"],
  slope_CI_low = hc_ci[2, 1],
  slope_CI_high = hc_ci[2, 2],
  slope_P = hc_cf[2, "Pr(>|t|)"],

  R2 = hc_sm$r.squared,
  adjusted_R2 = hc_sm$adj.r.squared
)

fwrite(
  hc_model_stats,
  file.path(stat_dir, "HC_reference_model_statistics.csv")
)

# ============================================================
# 15. Combine panels and save figure
# ============================================================

final_plot <- pA / pB +
  plot_layout(
    heights = c(1, 1.35)
  ) +
  plot_annotation(
    tag_levels = "A",
    tag_prefix = "",
    tag_suffix = ""
  ) &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 12
    ),
    plot.tag.position = c(0, 1)
  )

ggsave(
  filename = file.path(out_dir, "Fig1_tAge_panel.pdf"),
  plot = final_plot,
  width = 6.0,
  height = 6.8,
  units = "in"
)

# ============================================================
# 16. Print results
# ============================================================

cat("\n========== HC reference model ==========\n")
print(hc_model_stats)

cat("\n========== Panel A regression ==========\n")
print(lm_stats)

cat("\n========== Delta Age descriptive statistics ==========\n")
print(delta_desc)

cat("\n========== Delta Age omnibus tests ==========\n")
print(omnibus_stats)

cat("\n========== Delta Age pairwise tests ==========\n")
print(pairwise_stats)

cat("\nAnalysis completed.\n")
