#!/usr/bin/env Rscript
# ==============================================================================
# Build Visual & Interactive Gallery Assets for `glmmplanr`
# From the repository root with the matching package installed, run
# Rscript --vanilla inst/gallery/build_gallery.R --update-html
# Check the written interpretations against the updated figures and tables.
# Generates:
#   - man/figures/gallery_01_latin_square_3afc.png
#   - man/figures/gallery_02_incomplete_block_dgp.png
#   - man/figures/gallery_03_testlet_robustness.png
#   - man/figures/gallery_04_rasch_calibration.png
#   - gallery_payload.json in tempdir() (or --json-out=PATH)
#   - embedded explorer results with --update-html
# ==============================================================================

suppressPackageStartupMessages({
  library(glmmplanr)
  library(ggplot2)
  library(grid)
})

dir.create("man/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("inst/gallery", recursive = TRUE, showWarnings = FALSE)

save_two_panel <- function(path, p_left, p_right, width_px = 1860, height_px = 700, res = 132) {
  pad_theme <- ggplot2::theme(
    plot.margin = ggplot2::margin(12, 22, 12, 18),
    plot.title = ggplot2::element_text(size = 11.5, face = "bold"),
    plot.subtitle = ggplot2::element_text(size = 9.5, color = "#334155")
  )
  grDevices::png(filename = path, width = width_px, height = height_px, res = res)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    layout = grid::grid.layout(nrow = 1L, ncol = 2L, widths = grid::unit(c(1.04, 0.96), "null"))
  ))
  print(p_left + pad_theme, vp = grid::viewport(layout.pos.row = 1L, layout.pos.col = 1L))
  print(p_right + pad_theme, vp = grid::viewport(layout.pos.row = 1L, layout.pos.col = 2L))
}

# Minimal base-R JSON serializer (avoids extra package requirements)
to_json_val <- function(x) {
  if (is.null(x)) return("null")
  if (is.data.frame(x)) {
    rows <- lapply(seq_len(nrow(x)), function(i) {
      vals <- vapply(names(x), function(nm) {
        paste0('"', nm, '":', to_json_val(x[[nm]][i]))
      }, character(1L))
      paste0("{", paste(vals, collapse = ","), "}")
    })
    return(paste0("[", paste(rows, collapse = ","), "]"))
  }
  if (is.list(x)) {
    nms <- names(x)
    if (is.null(nms)) {
      return(paste0("[", paste(vapply(x, to_json_val, character(1L)), collapse = ","), "]"))
    }
    kv <- vapply(seq_along(x), function(i) {
      paste0('"', nms[i], '":', to_json_val(x[[i]]))
    }, character(1L))
    return(paste0("{", paste(kv, collapse = ","), "}"))
  }
  if (is.logical(x)) {
    s <- ifelse(is.na(x), "null", ifelse(x, "true", "false"))
    return(if (length(x) == 1L) s else paste0("[", paste(s, collapse = ","), "]"))
  }
  if (is.numeric(x)) {
    s <- ifelse(!is.finite(x), "null", format(round(x, 5L), trim = TRUE, scientific = FALSE))
    return(if (length(x) == 1L) s else paste0("[", paste(s, collapse = ","), "]"))
  }
  esc <- function(v) {
    v <- gsub("\\\\", "\\\\\\\\", as.character(v))
    v <- gsub('"', '\\\\"', v)
    v <- gsub("\n", "\\\\n", v)
    v <- gsub("\r", "", v)
    paste0('"', v, '"')
  }
  s <- ifelse(is.na(x), "null", esc(x))
  if (length(x) == 1L) s else paste0("[", paste(s, collapse = ","), "]")
}

workers_n <- min(4L, max(1L, parallel::detectCores(logical = FALSE), na.rm = TRUE))
cat(sprintf("=== Building glmmplanr Gallery (workers = %d) ===\n", workers_n))

# ------------------------------------------------------------------------------
# RECIPE 1: Psycholinguistics — 2x2 Latin-Square 3AFC Vocabulary Experiment
# ------------------------------------------------------------------------------
cat("[1/4] Recipe 1: Balanced 2x2 Latin-Square 3AFC Experiment...\n")
des1 <- design_crossed(
  factors = list(
    exposure = c("incidental", "intentional"),
    spacing  = c("massed", "distributed")
  ),
  allocation = "latin_square",
  contrast   = "sum",
  attrition  = 0.05
)
probs1 <- cell_probs_from_diffs(
  des1,
  baseline_prob = 0.64,
  effects_pp    = c(exposure = 9, spacing = 5, "exposure:spacing" = 3)
)
dgp1 <- calibrate_dgp(
  des1,
  cell_probs      = probs1,
  chance          = 1 / 3,
  subj_prob_range = c(0.45, 0.84),
  item_prob_range = c(0.46, 0.85),
  slope_sd_ratio  = 0.25,
  corr_structure  = 0.15
)
spec1 <- specify_target(
  dgp1,
  effect         = "exposure",
  scale          = "pp",
  criterion      = "both",
  power_min      = 0.80,
  ci_width       = 12.0,
  prob_se_method = "joint_delta",
  engine         = "bayes_laplace"
)
res1 <- optimize_sample_size(
  spec1,
  n_subj_range = c(24, 80),
  n_item_range = c(16, 48),
  prefer       = "balanced",
  method       = "grid",
  nsim_final   = 180,
  workers      = workers_n,
  seed         = 810101,
  verbose      = FALSE,
  control      = optimize_control(nsim_init = 60L, nsim_topup = 80L)
)

p1_left <- plot(res1, type = "contour", metric = "power") +
  labs(
    title = "A. 2D Power & Precision Surface (Latin-Square 3AFC)",
    subtitle = sprintf(
      "%d participants, %d items. Power %.1f%%. Mean interval width %.1f pp.",
      res1$optimal$n_subj, res1$optimal$n_item,
      res1$optimal$power * 100, res1$optimal$prob_ci_width_mean_pp
    )
  )
p1_right <- plot(res1, type = "pareto") +
  labs(
    title = "B. Non-Dominated Pareto Frontier",
    subtitle = "Circles show non-dominated designs. The diamond marks the selection."
  )
save_two_panel("man/figures/gallery_01_latin_square_3afc.png", p1_left, p1_right)

# ------------------------------------------------------------------------------
# RECIPE 2: Behavioral Experiment — Between-Subject Incomplete-Block & Calibration
# ------------------------------------------------------------------------------
cat("[2/4] Recipe 2: Between-Subject Incomplete-Block & Non-Collapsibility...\n")
des2 <- design_crossed(
  factors             = list(arm = c("control", "intervention")),
  allocation          = "between_subj",
  between_subj        = "arm",
  contrast            = "treatment",
  items_per_subject   = 16L,
  attrition           = 0.05,
  participant_dropout = 0.04,
  item_seed           = 402L
)
dgp2 <- calibrate_dgp(
  des2,
  cell_probs     = c(control = 0.60, intervention = 0.72),
  chance         = 0,
  subj_sd        = 1.05,
  item_sd        = 0.80,
  slope_sd_ratio = 0,
  corr_structure = 0
)
chk2 <- check_dgp(dgp2, plot = FALSE)

# Compute what happens if a user naively feeds qlogis(c(0.60, 0.72)) into a simulator
dgp2_naive <- dgp2
dgp2_naive$beta <- dgp2$beta_naive_logit
dgp2_naive$mu_cells <- stats::setNames(drop(des2$X_cells %*% dgp2_naive$beta), des2$cells$cell_name)
naive_marg <- vapply(seq_len(des2$n_cells), function(c_i) {
  w <- numeric(des2$n_cells); w[c_i] <- 1.0
  true_prob_effect(dgp2_naive, w, "marginal")
}, numeric(1L))

scale_df2 <- data.frame(
  cell = rep(c("Control (60%)", "Intervention (72%)"), each = 3L),
  quantity = factor(
    rep(c("Target Marginal (quad_prob)", "Conditional at u = 0", "Naive qlogis() Marginal"), 2L),
    levels = c("Target Marginal (quad_prob)", "Conditional at u = 0", "Naive qlogis() Marginal")
  ),
  prob = c(
    chk2$cell_diagnostics$quad_prob[1], chk2$cell_diagnostics$conditional_prob[1], naive_marg[1],
    chk2$cell_diagnostics$quad_prob[2], chk2$cell_diagnostics$conditional_prob[2], naive_marg[2]
  )
)

spec2 <- specify_target(
  dgp2,
  effect         = "arm",
  scale          = "pp",
  criterion      = "power",
  power_min      = 0.80,
  prob_se_method = "joint_delta",
  engine         = "bayes_laplace"
)
n_vec2 <- c(48L, 72L, 96L, 120L)
val_rows2 <- lapply(seq_along(n_vec2), function(k) {
  ns <- n_vec2[k]
  vd <- validate_design_point(spec2, n_subj = ns, n_item = 32L, nsim = 140L, seed = 820000L + k * 10L)
  vd$n_subj <- ns
  vd$n_item <- 32L
  vd
})
val_df2 <- do.call(rbind, val_rows2)

p2_left <- ggplot(scale_df2, aes(x = cell, y = prob * 100, fill = quantity)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64, color = "#0f172a", linewidth = 0.3) +
  geom_text(
    aes(label = sprintf("%.1f%%", prob * 100)),
    position = position_dodge(width = 0.72), vjust = -0.45, size = 3.2, fontface = "bold"
  ) +
  scale_fill_manual(
    name = NULL,
    values = c("#440154", "#21908C", "#BBDF27")
  ) +
  guides(fill = guide_legend(nrow = 2L)) +
  coord_cartesian(ylim = c(0, 88)) +
  labs(
    title = "A. Scale Non-Collapsibility (SD_subj = 1.05, SD_item = 0.80)",
    subtitle = sprintf(
      "Calibrated: +12.0 pp (beta = %.3f) vs. Naive qlogis: +%.1f pp (beta = %.3f)",
      dgp2$beta[2], (naive_marg[2] - naive_marg[1]) * 100, dgp2$beta_naive_logit[2]
    ),
    x = NULL, y = "Response Probability (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

val_plot_df2 <- rbind(
  data.frame(
    n_subj = val_df2$n_subj[val_df2$condition == "planned"],
    metric = "Planned Power (12 pp)",
    val = val_df2$detection[val_df2$condition == "planned"],
    lo = val_df2$detection_lo[val_df2$condition == "planned"],
    hi = val_df2$detection_hi[val_df2$condition == "planned"]
  ),
  data.frame(
    n_subj = val_df2$n_subj[val_df2$condition == "planned"],
    metric = "95% CI Coverage",
    val = val_df2$coverage[val_df2$condition == "planned"],
    lo = val_df2$coverage_lo[val_df2$condition == "planned"],
    hi = val_df2$coverage_hi[val_df2$condition == "planned"]
  ),
  data.frame(
    n_subj = val_df2$n_subj[val_df2$condition == "null"],
    metric = "Null Type I Error (0 pp)",
    val = val_df2$detection[val_df2$condition == "null"],
    lo = val_df2$detection_lo[val_df2$condition == "null"],
    hi = val_df2$detection_hi[val_df2$condition == "null"]
  )
)

val_plot_df2$metric <- factor(val_plot_df2$metric, levels = unique(val_plot_df2$metric)[c(1,3,2)])
targets <- data.frame(metric = levels(val_plot_df2$metric), target = c(80,5,95))
targets$metric <- factor(targets$metric, levels = levels(val_plot_df2$metric))
p2_right <- ggplot(val_plot_df2, aes(x = n_subj, y = val * 100)) +
  geom_hline(data = targets, aes(yintercept = target), linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = lo * 100, ymax = hi * 100), width = 3, color = "#2A788E") +
  geom_point(size = 2.5, color = "#440154") +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_x_continuous(breaks = n_vec2) +
  labs(
    title = "B. Validation with 16 of 32 items per participant",
    subtitle = "Bars show 95% Monte Carlo intervals. Dashed lines mark targets.",
    x = "Participants recruited", y = "Share of studies (%)"
  ) +
  theme_minimal(base_size = 11)

save_two_panel("man/figures/gallery_02_incomplete_block_dgp.png", p2_left, p2_right)

# ------------------------------------------------------------------------------
# RECIPE 3: Reading Comprehension & Explanatory IRT — Testlets & Multi-Scenario
# ------------------------------------------------------------------------------
cat("[3/4] Recipe 3: Testlet-Nested Passages & Multi-Scenario Robustness...\n")
des3 <- design_testlet(
  factors      = list(glossing = c("none", "marginal_gloss")),
  testlet_size = 4L,
  contrast     = "sum",
  attrition    = 0.03
)
probs3 <- cell_probs_from_diffs(des3, baseline_prob = 0.66, effects_pp = c(glossing = 8))
dgp3 <- calibrate_dgp(
  des3,
  cell_probs     = probs3,
  chance         = 0.25,
  subj_sd        = 0.75,
  item_sd        = 0.50,
  slope_sd_ratio = 0.20,
  corr_structure = 0.10,
  control        = calibrate_control(
    testlet_sd             = 0.45,
    participant_testlet_sd = 0.30
  )
)
spec3 <- specify_target(
  dgp3,
  effect         = "glossing",
  scale          = "pp",
  criterion      = "power",
  power_min      = 0.80,
  prob_se_method = "joint_delta",
  engine         = "bayes_laplace"
)
scens3 <- scenario_dgps(
  dgp3,
  effect          = "glossing",
  effect_diffs_pp = c(conservative_6pp = 6, standard_8pp = 8, optimistic_10pp = 10)
)
res3 <- optimize_sample_size(
  spec3,
  n_subj_range      = c(24, 72),
  n_item_range      = c(16, 48),
  prefer            = "balanced",
  scenarios         = scens3,
  standard_scenario = "standard_8pp",
  method            = "grid",
  nsim_final        = 150,
  workers           = workers_n,
  seed              = 830303,
  verbose           = FALSE,
  control           = optimize_control(nsim_init = 50L, nsim_topup = 60L)
)

se3 <- res3$robust$scenario_evaluations
is_choice <- function(z) with(se3, n_subj == z$n_subj & n_item == z$n_item)
shown <- se3[is_choice(res3$robust$optimal_standard) | is_choice(res3$robust$optimal_robust), ]
shown$design <- sprintf("%d readers, %d items", shown$n_subj, shown$n_item)
shown$effect <- factor(shown$scenario,
  levels = c("conservative_6pp", "standard_8pp", "optimistic_10pp"),
  labels = c("+6 pp", "+8 pp", "+10 pp"))
p3_left <- ggplot(shown, aes(x = effect, y = power * 100, colour = effect)) +
  geom_hline(yintercept = 80, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = power_mc_lo * 100, ymax = power_mc_hi * 100), width = .15) +
  geom_point(size = 3) +
  geom_text(aes(y = power_mc_lo * 100 - 3, label = sprintf("%.1f%%", power * 100)),
            color = "#111827", size = 3.2) +
  scale_colour_viridis_d(end = .56, guide = "none") +
  facet_wrap(~design) +
  labs(
    title = "A. Power at the two selected reading designs",
    subtitle = "The dashed line marks 80% power. Bars show 97.5% Monte Carlo intervals.",
    x = "Assumed accuracy gain (percentage points)", y = "Power (%)"
  ) +
  theme_minimal(base_size = 11)

sens3 <- res3$sensitivity
p3_right <- ggplot(sens3, aes(x = factor(sprintf("%.2fx", slope_multiplier)), y = power * 100, fill = decision_status)) +
  geom_hline(yintercept = 80, linetype = "dashed", color = "#64748b", linewidth = 0.6) +
  geom_col(width = 0.52, color = "#0f172a", linewidth = 0.35) +
  geom_errorbar(aes(ymin = power_mc_lo * 100, ymax = power_mc_hi * 100), width = 0.16, linewidth = 0.65) +
  geom_text(
    aes(y = power_mc_lo * 100 - 9, label = sprintf("%.1f%%\n%s", power * 100, decision_status)),
    color = "white", fontface = "bold", size = 3.2
  ) +
  scale_fill_manual(guide = "none",
    values = c("pass" = "#2A788E", "indeterminate" = "#414487", "fail" = "#440154")
  ) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    title = sprintf("B. Slope sensitivity with %d readers and %d items",
                    res3$optimal$n_subj, res3$optimal$n_item),
    subtitle = "Separate check at +6 pp with 200 studies per point and 95% intervals.",
    x = "Random-slope SD multiplier", y = "Power (%)"
  ) +
  theme_minimal(base_size = 11)

save_two_panel("man/figures/gallery_03_testlet_robustness.png", p3_left, p3_right)

# ------------------------------------------------------------------------------
# RECIPE 4: Psychometrics — Random-Item vs. Fixed-Item-Bank Rasch Calibration
# ------------------------------------------------------------------------------
cat("[4/4] Recipe 4: Random-Item vs. Fixed-Item-Bank Rasch Calibration...\n")
des5 <- design_crossed(list(), allocation = "crossed")
dgp5 <- calibrate_dgp(des5, cell_probs = 0.65, chance = 0, subj_sd = 0.85, item_sd = 0.65)
rasch_grid5 <- expand.grid(n_subj = c(60L, 90L, 120L, 160L), n_item = c(16L, 24L, 36L))
rasch_rand5 <- plan_rasch_precision(
  dgp5,
  designs   = rasch_grid5,
  max_error = c(ability = 0.50, difficulty = 0.30, item_sd = 0.22),
  assurance = 0.80,
  nsim      = 120L,
  engine    = "cpp_laplace",
  workers   = workers_n,
  seed      = 850501L
)

b_bank5 <- c(-3.0, seq(-1.1, 1.1, length.out = 14L), 3.0)
n_bank_subj5 <- c(40L, 80L, 120L, 180L, 240L)
bank_mml5 <- plan_rasch_fixed_bank(
  item_difficulties = b_bank5,
  n_subj            = n_bank_subj5,
  person_sd         = 0.85,
  max_error         = c(difficulty = 0.45, difficulty_max_abs_error = 0.60),
  method            = "fixed_item",
  engine            = "mml",
  assurance         = 0.80,
  nsim              = 120L,
  workers           = workers_n,
  seed              = 850502L
)
bank_eb5 <- plan_rasch_fixed_bank(
  item_difficulties = b_bank5,
  n_subj            = n_bank_subj5,
  person_sd         = 0.85,
  max_error         = c(difficulty = 0.45, difficulty_max_abs_error = 0.60),
  method            = "random_item",
  engine            = "cpp_laplace",
  assurance         = 0.80,
  nsim              = 120L,
  workers           = workers_n,
  seed              = 850502L
)

rj5 <- subset(as.data.frame(rasch_rand5), target == "joint")
p5_left <- ggplot(rj5, aes(x = n_subj, y = attainment * 100, color = factor(n_item), group = factor(n_item))) +
  geom_hline(yintercept = 80, linetype = "dashed", color = "#64748b", linewidth = 0.6) +
  geom_errorbar(aes(ymin = mc_lo * 100, ymax = mc_hi * 100), width = 4.0, alpha = 0.65) +
  geom_line(linewidth = 1.0) +
  geom_point(aes(shape = decision), size = 3.2) +
  scale_color_manual(name = "Items (N_item)", values = c("16" = "#440154", "24" = "#35608D", "36" = "#21908C")) +
  scale_shape_manual(name = "Decision", values = c(pass = 16, indeterminate = 17, fail = 4)) +
  scale_x_continuous(breaks = c(60, 90, 120, 160)) +
  coord_cartesian(ylim = c(0, 102)) +
  labs(
    title = "A. Random-Item Rasch Precision",
    subtitle = "Joint assurance: Ability <= 0.50, Diff <= 0.30, Item SD <= 0.22",
    x = "Number of Examinees (N_subj)",
    y = "Joint Attainment Rate (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = grid::unit(1, "pt"),
    plot.title = element_text(face = "bold")
  )

b_comb5 <- rbind(
  transform(subset(as.data.frame(bank_mml5), target %in% c("difficulty", "difficulty_max_abs_error")),
            estimator = "Fixed-Item MML"),
  transform(subset(as.data.frame(bank_eb5), target %in% c("difficulty", "difficulty_max_abs_error")),
            estimator = "Random-Item EB")
)
b_comb5$series <- paste0(
  b_comb5$estimator, " — ",
  ifelse(b_comb5$target == "difficulty", "Bank RMSE <= 0.45", "All 16 Items |err| <= 0.60")
)

p5_right <- ggplot(b_comb5, aes(x = n_subj, y = attainment * 100, color = series, linetype = series)) +
  geom_hline(yintercept = 80, linetype = "dashed", color = "#64748b", linewidth = 0.6) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.8) +
  scale_color_manual(
    name = NULL,
    values = c(
      "Fixed-Item MML — Bank RMSE <= 0.45" = "#35608D",
      "Random-Item EB — Bank RMSE <= 0.45" = "#21908C",
      "Fixed-Item MML — All 16 Items |err| <= 0.60" = "#440154",
      "Random-Item EB — All 16 Items |err| <= 0.60" = "#22A884"
    )
  ) +
  scale_linetype_manual(
    name = NULL,
    values = c(
      "Fixed-Item MML — Bank RMSE <= 0.45" = "solid",
      "Random-Item EB — Bank RMSE <= 0.45" = "longdash",
      "Fixed-Item MML — All 16 Items |err| <= 0.60" = "twodash",
      "Random-Item EB — All 16 Items |err| <= 0.60" = "dotted"
    )
  ) +
  scale_x_continuous(breaks = n_bank_subj5) +
  coord_cartesian(ylim = c(0, 102)) +
  guides(color = guide_legend(ncol = 1L), linetype = guide_legend(ncol = 1L)) +
  labs(
    title = "B. Fixed 16-Item Bank (+/-3.0 Logit Anchors)",
    subtitle = "The worst-item target needs more examinees than the bank RMSE target.",
    x = "Number of Examinees (N_subj)",
    y = "Attainment Rate (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", legend.text = element_text(size = 8.8), plot.title = element_text(face = "bold"))

save_two_panel("man/figures/gallery_04_rasch_calibration.png", p5_left, p5_right)

# ------------------------------------------------------------------------------
# Export JSON payload for Interactive HTML Gallery
# ------------------------------------------------------------------------------
ver1_cols <- c(
  "n_subj", "n_item", "n_trials_scheduled", "n_trials_expected", "nsim", "mc_conf_level_used",
  "power", "power_mc_lo", "power_mc_hi",
  "prob_ci_width_mean_pp", "aipe_prob", "joint_prob",
  "valid_rate", "singular_rate", "decision_status"
)
ver1_df <- as.data.frame(res1)
ver1_df <- ver1_df[order(ver1_df$n_item, ver1_df$n_subj), ver1_cols, drop = FALSE]
par1_keys <- paste(res1$verified_pareto$n_subj, res1$verified_pareto$n_item)
ver1_df$is_pareto <- paste(ver1_df$n_subj, ver1_df$n_item) %in% par1_keys

payload <- list(
  recipe1 = list(
    optimal = as.list(res1$optimal[1L, ver1_cols, drop = FALSE]),
    grid = ver1_df,
    report_en = report_plan(res1, print_output = FALSE)
  ),
  recipe2 = list(
    scale_shift = scale_df2,
    beta_calibrated = unname(dgp2$beta[2]),
    beta_naive = unname(dgp2$beta_naive_logit[2]),
    naive_diff_pp = (naive_marg[2] - naive_marg[1]) * 100,
    validation = val_df2[, c("condition", "n_subj", "n_item", "nsim", "n_valid", "detection", "detection_lo", "detection_hi", "coverage", "coverage_lo", "coverage_hi")]
  ),
  recipe3 = list(
    optimal_standard = as.list(res3$robust$optimal_standard[1L, c("n_subj", "n_item", "n_trials_scheduled", "power", "prob_ci_width_mean_pp")]),
    optimal_robust = as.list(res3$robust$optimal_robust[1L, c("n_subj", "n_item", "n_trials_scheduled", "power", "prob_ci_width_mean_pp")]),
    delta_subj = res3$robust$delta_subj,
    delta_item = res3$robust$delta_item,
    scenarios = se3[, c("scenario", "n_subj", "n_item", "n_trials_scheduled", "nsim", "power", "power_mc_lo", "power_mc_hi", "prob_ci_width_mean_pp", "decision_status")],
    sensitivity = sens3[, c("scenario", "slope_multiplier", "power", "power_mc_lo", "power_mc_hi", "prob_ci_width_mean_pp", "decision_status")],
    report_en = report_plan(res3, print_output = FALSE)
  ),
  recipe4 = list(
    random_rasch = rj5[, c("n_subj", "n_item", "nsim", "attainment", "mc_lo", "mc_hi", "decision")],
    fixed_bank = b_comb5[, c("estimator", "target", "n_subj", "n_item", "nsim", "n_extreme_item_reps", "attainment", "mc_lo", "mc_hi", "decision")]
  )
)

# Keep the explorer self-contained for local R installations and Pages.
# Replace just the result block, using the same fits as the four figures.
update_explorer <- function(payload, res1, shown, path = "inst/gallery/index.html") {
  grid <- payload$recipe1$grid
  small <- with(grid, data.frame(s = n_subj, i = n_item, tr = n_trials_scheduled,
    ex = n_trials_expected, p = power, lo = power_mc_lo, hi = power_mc_hi,
    w = prob_ci_width_mean_pp, aipe = aipe_prob, jt = joint_prob,
    st = decision_status, par = is_pareto, n = nsim, level = mc_conf_level_used))
  choices <- c("balanced", "fewer_subj", "fewer_items", "fewer_trials")
  winners <- lapply(setNames(choices, choices), function(rule) {
    opt <- switch_preference(res1, rule, verbose = FALSE)$optimal
    id <- which(small$s == opt$n_subj & small$i == opt$n_item & small$par)
    stopifnot(length(id) == 1L)
    id - 1L
  })
  pass <- payload$recipe3
  pass$report_en <- NULL
  pass$scenarios <- shown[, names(pass$scenarios), drop = FALSE]
  data <- list(winners = winners, report = payload$recipe1$report_en,
    validation = payload$recipe2$validation, passages = pass, rasch = payload$recipe4)
  src <- readLines(path, encoding = "UTF-8")
  start <- which(src == "// Begin gallery results")
  end <- which(src == "// End gallery results")
  stopifnot(length(start) == 1L, length(end) == 1L, start < end)
  rows <- gsub("},{", "},\n{", to_json_val(small), fixed = TRUE)
  writeLines(c(src[seq_len(start)], paste0("const GRID_R1 = ", rows, ";"),
    paste0("const gallery = ", to_json_val(data), ";"), src[end:length(src)]), path)
}

args <- commandArgs(trailingOnly = TRUE)
if ("--update-html" %in% args) update_explorer(payload, res1, shown)
hit_json <- grep("^--json-out=", args, value = TRUE)
json_out <- if (length(hit_json)) {
  sub("^--json-out=", "", hit_json[1L])
} else {
  file.path(tempdir(), "gallery_payload.json")
}
writeLines(to_json_val(payload), json_out)
cat(sprintf("=== Gallery build completed! JSON payload written to: %s ===\n", json_out))
print(list.files("man/figures", full.names = TRUE))
