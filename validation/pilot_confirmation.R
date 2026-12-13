# Fresh checks of one candidate after the 1,024-draw comparison.
# Keep separate from the pilot scoring table and the exploratory width runs.
# Fixed before confirmation: 6,400 per condition (about +/- 1 pp at .80),
# full width <= 15 pp AND exclusion of zero in the same planned study.
source("validation/pilot_selection.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(!length(args) || identical(args, "--stress"))
stress <- length(args) > 0
path <- if (stress) "validation/pilot_stress.rds" else "validation/pilot_confirmation.rds"
if (file.exists(path)) stop("Use a fresh checkout to preserve the saved confirmation.")
g <- pop$dgp
if (stress) g <- calibrate_dgp(g$design, g$target_cell_probs, subj_sd = g$tau_subj,
  item_sd = 1.25 * g$tau_item, corr_structure = g$corr_structure)
target <- specify_target(g, "situ", "pp", criterion = "joint", ci_width = 15,
  power_min = .80, engine = "bayes_laplace", analysis_re = "maximal",
  prob_se_method = "joint_delta", reporting = if (stress) list(outcome = "endorsement",
    comparison = "self minus other",
    assumption_source = "VerbAgg with item SD times 1.25, illustrative .55 and .45"))
limits <- c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075)
stopifnot(identical(settings$limits, limits), target$failure_policy == "effective",
          target$mc_conf_level == .95, abs(target$true_effect_target + 10) < 1e-7)
confirmation <- validate_design_point(target, 80L, 120L, nsim = 6400L,
  seed = if (stress) 774402L else 774401L, limits = limits, verbose = TRUE)
saveRDS(confirmation, path)
saved <- readRDS(path)
stopifnot(identical(summary(saved), summary(confirmation)),
          identical(report_plan(saved, FALSE), report_plan(confirmation, FALSE)))
print(summary(saved))
print(saved[c("condition", "n_valid", "detection", "coverage",
              "width_attainment", "joint_attainment", "joint_attainment_lo")])
