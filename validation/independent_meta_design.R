# Reproduce the independent-study benchmark from an installed glmmplanr 0.1.1.
# Run from the repository root: Rscript validation/independent_meta_design.R
library(glmmplanr)
stopifnot(as.character(packageVersion("glmmplanr")) == "0.1.1")
des <- design_crossed(list(teaching = c("usual", "new")), allocation = "latin_square")
dgp <- calibrate_dgp(des, c(usual = .50, new = .54), subj_sd = .6, item_sd = .4)
candidates <- list(
  twelve_sites = data.frame(n_subj = rep(60L, 12), n_item = 24L),
  eight_sites = data.frame(n_subj = rep(90L, 8), n_item = 48L)
)
# Forked workers can run without a socket listener on Unix.
backend <- if (.Platform$OS.type == "unix") "multicore" else "auto"
rows <- list()
for (scale in c("logit", "pp")) {
  spec <- specify_target(dgp, "teaching", scale = scale, criterion = "joint",
    ci_width = if (scale == "pp") 8 else .35, prob_se_method = "joint_delta",
    analysis_re = "intercept_only")
  for (candidate in names(candidates)) {
    seed <- 4130L + length(rows)
    out <- evaluate_meta_design(spec, candidates[[candidate]], tau = .20,
      nsim = 512L, seed = seed, workers = 4L, parallel_backend = backend)
    rows[[length(rows) + 1L]] <- data.frame(candidate, seed,
      scheduled_trials = sum(out$studies$scheduled_trials), out$summary)
    write.csv(do.call(rbind, rows), "validation/independent_meta_design.csv", row.names = FALSE)
    message(scale, " ", candidate, " complete")
  }
}
