# Run from the package root. Four illustrative checks, each with fresh streams.
# At 1,024 draws the pointwise 95% half-width is about .025 at .80
# and .014 at .05. No top-ups or pooling with the exploratory grid.
if (!"package:glmmplanr" %in% search()) library(glmmplanr)
limits <- c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075)
points <- data.frame(n = c(120L, 240L, 80L, 80L), items = c(96L, 48L, 48L, 48L),
  seed = 614810L + 1:4, row.names = c("more_words", "more_learners", "fitted", "smaller"))

# Use the exact independent centered slope SDs from the grid, with the published
# full interaction. Preserve fixed predictors when changing treatment coding.
ref <- study_reference("monaghan_2026", "S2", 2, "bilingual")
g <- dgp_from_parameters(ref)
d <- design_crossed(ref$design$factors, between_item = "mapping", between_subj = "training")
slopes <- subset(read.csv("validation/monaghan/slopes.csv"),
                 optimizer == "bobyqa" & converged & !singular)
stopifnot(nrow(slopes) == 1L, identical(d$cells$cell_name, names(g$mu_cells)))
words <- dgp_from_parameters(d, qr.solve(d$X_cells, g$mu_cells),
  c(ref$subj_sd, slopes$participant_mapping_sd), c(ref$item_sd, slopes$word_training_sd),
  source = c(ref$source, list(slopes = "Exploratory independent centered slopes from 16 words",
                             effect = "Full reported logit interaction")))
stopifnot(max(abs(words$mu_cells - g$mu_cells)) < 1e-10)
word_target <- specify_target(words, ref$effect, scale = "logit", engine = "bayes_laplace",
                              prob_se_method = "joint_delta", power_min = .8)

# A separate illustration using public data as a pilot. Preserve the slope
# covariance, varying only the marginal probabilities supplied for planning.
pilot <- transform(lme4::VerbAgg, y = r2 == "Y")
fit <- lme4::glmer(y ~ situ + (1 + situ | id) + (1 | item), pilot, family = binomial())
pd <- design_crossed(list(situ = c("other", "self")), "between_item", contrast = "treatment")
pilot_target <- function(probs = NULL) {
  model <- dgp_from_fit(fit, pd, "id", "item", cell_probs = probs,
    source = list(data = "lme4 Verbal Aggression", score = "r2 == Y",
                  use = "Illustrative pilot, self minus other"))
  specify_target(model, "situ", "pp", prob_se_method = "joint_delta",
    engine = "bayes_laplace", power_min = .8)
}
targets <- list(word_target, word_target, pilot_target(), pilot_target(c(other = .55, self = .45)))
stopifnot(identical(targets[[3]]$dgp$Sigma_subj, targets[[4]]$dgp$Sigma_subj),
          identical(targets[[3]]$dgp$Sigma_item, targets[[4]]$dgp$Sigma_item))
run <- function(i) {
  v <- validate_design_point(targets[[i]], points$n[i], points$items[i],
    nsim = 1024L, seed = points$seed[i], limits = limits)
  stopifnot(identical(v$condition, c("null", "planned")), all(v$nsim == 1024L))
  v
}
results <- parallel::mclapply(seq_along(targets), run, mc.set.seed = FALSE,
  mc.cores = if (.Platform$OS.type == "windows") 1L else 3L)
stopifnot(all(vapply(results, inherits, FALSE, "glmmplanr_validation")))
names(results) <- rownames(points)
path <- "validation/allocation_evidence.rds"
saveRDS(results, path)
saved <- readRDS(path)
stopifnot(identical(lapply(saved, summary), lapply(results, summary)),
          identical(lapply(saved, report_plan, FALSE), lapply(results, report_plan, FALSE)))
print(do.call(rbind, lapply(saved, summary)))
