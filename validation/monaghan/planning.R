# New balanced study, one response per participant-word pair.
# Run from the repository root with glmmplanr 0.1.3 loaded or installed.
if (!"package:glmmplanr" %in% search()) library(glmmplanr)
study <- study_reference("monaghan_2026", table = "S2", block = 2, language = "bilingual")
models <- scenario_dgps(dgp_from_parameters(study),
                        effect_multiplier = c(null = 0, half = .5, reported = 1))
use_slopes <- "--slopes" %in% commandArgs(trailingOnly = TRUE)
if (use_slopes || "--centered" %in% commandArgs(trailingOnly = TRUE)) {
  slopes <- read.csv("validation/monaghan/slopes.csv")
  fit <- subset(slopes, optimizer == "bobyqa" & converged & !singular)
  stopifnot(nrow(fit) == 1)
  if (!use_slopes) {
    fit$participant_mapping_sd <- 0
    fit$word_training_sd <- 0
  }
  des <- design_crossed(study$design$factors, between_item = "mapping",
                        between_subj = "training", contrast = "sum")
  # Preserve each scenario's fixed cell logits, change the random slope basis.
  models <- lapply(models, function(g) {
    stopifnot(identical(des$cells$cell_name, names(g$mu_cells)))
    b <- qr.solve(des$X_cells, g$mu_cells)
    dgp_from_parameters(des, b,
      subj_sd = c(study$subj_sd, fit$participant_mapping_sd),
      item_sd = c(study$item_sd, fit$word_training_sd),
      source = c(study$source, list(slopes = if (use_slopes)
        "Exploratory centered independent slope refit" else "Centered intercept-only control")))
  })
}
sizes <- data.frame(people = c(80L, 160L, 240L), words = c(16L, 48L, 64L))
points <- expand.grid(model = names(models), size = seq_len(nrow(sizes)), stringsAsFactors = FALSE)
one_point <- function(i) {
  label <- points$model[i]
  j <- points$size[i]
  sp <- specify_target(models[[label]], effect = study$effect, scale = "logit",
                       analysis_re = "match_dgp", engine = "bayes_laplace",
                       prob_se_method = "joint_delta")
  # Reuse the random streams at a given size across the three effects.
  v <- evaluate_design_point(sp, sizes$people[j], sizes$words[j], nsim = 512L,
                             stream_seeds = 130100L + j)
  data.frame(sizes[j, ], scenario = label, logit = sp$true_beta, pp = sp$true_prob_diff_pp,
             v[c("nsim", "n_valid", "power", "power_mc_lo", "power_mc_hi", "coverage",
                 "logit_ci_width_mean")], row.names = NULL)
}
runs <- parallel::mclapply(seq_len(nrow(points)), one_point,
                            mc.cores = if (.Platform$OS.type == "windows") 1L else 3L,
                            mc.set.seed = FALSE)
stopifnot(all(vapply(runs, is.data.frame, logical(1))))
results <- do.call(rbind, runs)
print(results)
file <- if (use_slopes) "planning_slopes.csv" else if ("--centered" %in% commandArgs(trailingOnly = TRUE))
  "planning_centered.csv" else "planning.csv"
write.csv(results, file.path("validation/monaghan", file), row.names = FALSE)
