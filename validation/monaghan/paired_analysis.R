# Run from the package root. Keep the generating slopes fixed and fit two
# analyses to each response vector. 1,024 pairs per condition give an MCSE
# of about 1.7 percentage points for 30% discordance and a small difference.
if (!"package:glmmplanr" %in% search()) library(glmmplanr)
study <- study_reference("monaghan_2026", "S2", 2, "bilingual")
inputs <- scenario_dgps(dgp_from_parameters(study), effect_multiplier = c(null = 0, half = .5))
centered <- design_crossed(study$design$factors, between_item = "mapping",
                           between_subj = "training", contrast = "sum")
schedule <- generate_design_schedule(centered, 240L, 64L)
sd_fit <- subset(read.csv("validation/monaghan/slopes.csv"),
                 optimizer == "bobyqa" & converged & !singular)
stopifnot(nrow(sd_fit) == 1L)
specs <- lapply(inputs, function(g) {
  stopifnot(identical(names(g$mu_cells), centered$cells$cell_name))
  model <- dgp_from_parameters(centered, qr.solve(centered$X_cells, g$mu_cells),
    c(study$subj_sd, sd_fit$participant_mapping_sd), c(study$item_sd, sd_fit$word_training_sd))
  target <- function(re) specify_target(model, study$effect, scale = "logit",
    analysis_re = re, engine = "bayes_laplace", prob_se_method = "joint_delta")
  list(slopes = target("uncorrelated"), intercepts = target("intercept_only"))
})
n <- 1024L
set.seed(614815L, "L'Ecuyer-CMRG", "Inversion", "Rejection")
streams <- vector("list", 2L * n)
streams[[1]] <- .Random.seed
for (i in 2:length(streams)) streams[[i]] <- parallel::nextRNGStream(streams[[i - 1L]])
pair <- function(i) {
  condition <- if (i <= n) "null" else "half"
  models <- specs[[condition]]
  truth <- if (condition == "null") 0 else log(.62) / 2
  stopifnot(abs(models$slopes$true_beta - truth) < 1e-10)
  assign(".Random.seed", streams[[i]], envir = .GlobalEnv)
  trials <- simulate_dgp_data(models$slopes$dgp, schedule = schedule)
  fit <- summary(check_robustness(models, trials))
  stopifnot(all(fit$n_used == 15360L), all(fit$engine == "bayes_laplace"),
            identical(fit$analysis_re, c("uncorrelated", "intercept_only")))
  valid <- fit$interval_available & fit$status == "converged"
  data.frame(condition, pair = i, response = rlang::hash(as.integer(trials$y)),
    fit[c("specification", "estimate", "std_error", "lower", "upper", "status", "reason")],
    valid, detected = valid & (fit$lower > 0 | fit$upper < 0),
    covered = valid & fit$lower <= truth & fit$upper >= truth)
}
out <- parallel::mclapply(seq_along(streams), pair, mc.set.seed = FALSE,
  mc.cores = if (.Platform$OS.type == "windows") 1L else 3L)
stopifnot(all(vapply(out, is.data.frame, FALSE)))
runs <- do.call(rbind, out)
stopifnot(length(unique(runs$response)) == 2L * n)
saveRDS(runs, "validation/monaghan/paired_analysis.rds")
for (condition in names(specs)) {
  x <- runs[runs$condition == condition, ]
  a <- subset(x, specification == "slopes")
  b <- subset(x, specification == "intercepts")
  stopifnot(identical(a$pair, b$pair), identical(a$response, b$response))
  delta <- as.integer(b$detected) - as.integer(a$detected)
  print(condition)
  print(table(slopes_valid = a$valid, intercepts_valid = b$valid))
  print(table(slopes_detected = a$detected, intercepts_detected = b$detected))
  print(c(change = mean(delta), paired_mcse = sd(delta) / sqrt(n)))
  print(sapply(list(slopes = a, intercepts = b), function(z)
    c(valid = sum(z$valid), hits = sum(z$detected), covers = sum(z$covered),
      mean_width = mean((z$upper - z$lower)[z$valid]))))
}
