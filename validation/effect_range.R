# Run from the repository root with glmmplanr 0.1.3 installed.
# The range and margins illustrate planning assumptions at one chosen visit.
library(glmmplanr)
d <- design_crossed(list(method = c("restudy", "retrieval")), contrast = "treatment")
model <- calibrate_dgp(d, c(.65, .65), chance = 1/3, subj_sd = 1.289, item_sd = .426)
pairs <- data.frame(n_subj = c(48, 96, 144, 192), n_item = c(24, 48, 32, 36))
run <- function(goal, endpoints, margin, seed, g = model, effect = "method", a = pairs) {
  plan_effect_range(g, effect, endpoints, a, goal, margin, n_points = 3,
    alpha = .025, equivalence_alpha = .025, power_min = .80, max_error = .05,
    min_valid_rate = .99, nsim = 128, nsim_verify = 2048, seed = seed,
    workers = as.integer(Sys.getenv("RANGE_WORKERS", "1")),
    parallel_backend = Sys.getenv("RANGE_BACKEND", "auto"))
}
examples <- list(
  difference = list(c(4, 5), NULL, 10410000L),
  equivalence = list(c(-1, 1), 5, 10420000L),
  both = list(c(4, 5), 9, 10430000L)
)
if (identical(commandArgs(TRUE), "published")) {
  # Table 5 projection, local minus global at one label, bilingual profile.
  # The true effects below are assumptions, not estimates from the paper.
  study <- study_reference("monaghan_2026", table = "5", language = "bilingual")
  a <- data.frame(n_subj = c(80, 320, 320, 640, 960), n_item = c(16, 16, 32, 16, 16))
  p <- run("difference", c(-5, -4), NULL, 10440000L,
           dgp_from_parameters(study), "training", a)
  print(summary(p))
  saveRDS(p, "validation/monaghan/effect_range.rds")
} else {
  results <- lapply(names(examples), function(goal) {
    message(goal)
    p <- do.call(run, c(list(goal), examples[[goal]]))
    print(summary(p))
    p
  })
  names(results) <- names(examples)
  saveRDS(results, "validation/effect_range.rds")
}
