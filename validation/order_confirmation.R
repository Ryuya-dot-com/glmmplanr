# Freeze the two grid choices before independent validation.
# Run from the package root after order_planning.R.
if (!"package:glmmplanr" %in% search()) library(glmmplanr)
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else "validation"
runs <- readRDS(file.path(out, "order_planning.rds"))
grid <- (5:150)/1000
balance <- compare_alpha(runs$clean, grid, beta_ratio = 4)
loss <- compare_alpha(runs$clean, grid, cost_ratio = 4, prior_null = .5)
stopifnot(identical(balance$alpha[balance$candidate], .018),
          identical(loss$alpha[loss$candidate], .012))
clean <- attr(runs$clean, "validation_settings")
history <- attr(runs$limited_shift, "validation_settings")
# Independent of selection. Share the same fresh draws for both thresholds.
# The estimation interval stays at 95% for both analyses.
confirm <- validate_design_point(clean$spec, 48, 24, nsim = 8192L, seed = 776211L,
  limits = clean$limits, keep_estimates = TRUE)
# The null for the schedule-averaged accuracy difference is a different population.
g <- history$spec$dgp
g$position_distribution <- NULL
sp <- specify_target(g, "method", "pp", prob_se_method = "joint_delta")
scheduled <- validate_design_point(sp, 48, 24, nsim = 4096L, seed = 776212L,
  limits = history$limits, keep_estimates = TRUE)
stopifnot(abs(scheduled$true_target[1]) < 1e-8,
          abs(scheduled$true_target[2] - history$spec$true_prob_diff_pp) < 1e-8)
saveRDS(list(confirm = confirm, scheduled = scheduled), file.path(out, "order_confirmation.rds"))
print(compare_alpha(confirm, .018, beta_ratio = 4))
print(compare_alpha(confirm, .012, cost_ratio = 4, prior_null = .5))
print(scheduled[, 1:13])
