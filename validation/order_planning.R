# Run from the package root with the matching glmmplanr installed.
# Rscript --vanilla validation/order_planning.R [output-directory]
if (!"package:glmmplanr" %in% search()) library(glmmplanr)
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else "validation"
ref <- parameter_reference("3afc")
n <- 4096L
limits <- c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075)
methods <- c("restudy", "retrieval")
# Test-item history, not the order in which the words were learnt.
# Only retrieval followed by restudy is affected in the stress scenario.
history <- matrix(c(0,.4,0,0), 2L, dimnames = list(methods, methods))
profiles <- c("limited", "limited_shift", "shuffled", "shuffled_shift", "between", "clean")
make_target <- function(profile) {
  between <- profile == "between"
  limited <- startsWith(profile, "limited") || profile == "clean"
  d <- design_crossed(list(method = methods),
    allocation = if (between) "between_subj" else "latin_square",
    order_seed = 2026, position_balance = TRUE, max_run = if (limited) 2, block_size = 8)
  proc <- if (profile != "clean") trial_process(linear = -.4, lapse = c(.01,.08),
    carryover = if (between || endsWith(profile, "_shift")) history)
  g <- calibrate_dgp(d, c(.60,.70), ref$chance, ref$subj_sd, ref$item_sd,
                     corr_structure = 0, trial_process = proc)
  specify_target(g, "method", "logit", prob_se_method = "joint_delta")
}
# Reuse response streams for the two generators of each schedule with and
# without a carryover shift. Different layouts are distinct comparisons.
seeds <- c(776111L,776111L,776112L,776112L,776113L,776114L)
runs <- parallel::mclapply(seq_along(profiles), function(i) {
  sp <- make_target(profiles[i])
  v <- validate_design_point(sp, 48, 24, nsim = n, seed = seeds[i],
    limits = limits, keep_estimates = TRUE)
  stopifnot(v$true_target[1] == 0, v$true_target[2] > 0, all(v$nsim == n))
  v
}, mc.cores = if (.Platform$OS.type == "windows") 1L else 4L, mc.set.seed = FALSE)
stopifnot(all(vapply(runs, inherits, TRUE, "glmmplanr_validation")))
names(runs) <- profiles
saveRDS(runs, file.path(out, "order_planning.rds"))
print(do.call(rbind, lapply(runs, function(v)
  data.frame(fpr = v$detection[1], power = v$detection[2], coverage = v$coverage[2],
             valid = min(v$valid_rate), decision = summary(v)$decision))))

# Mixed design. Method varies within each person. Two between-person
# contexts have the same true probabilities. Fit the interaction as well.
mixed <- design_crossed(list(method = methods, context = c("X","Y")),
  between_subj = "context", order_seed = 2026, position_balance = TRUE,
  max_run = 2, block_size = 8)
cells <- as.character(mixed$cells$cell_name)
idx <- match(mixed$cells$method, methods)
shift <- history[idx,idx]
dimnames(shift) <- list(cells,cells)
mixed_runs <- lapply(c(FALSE, TRUE), function(on) {
  proc <- trial_process(linear = -.4, lapse = c(.01,.08), carryover = if (on) shift)
  g <- calibrate_dgp(mixed, c(.60,.70)[idx], ref$chance, ref$subj_sd, ref$item_sd,
                     corr_structure = 0, trial_process = proc)
  sp <- specify_target(g, "method", "logit", prob_se_method = "joint_delta")
  stopifnot(abs(sp$true_beta - runs$limited$true_target[2]) < 1e-9)
  validate_design_point(sp, 48, 24, nsim = n, seed = 776115L,
                        limits = limits, keep_estimates = TRUE)
})
names(mixed_runs) <- c("mixed","mixed_shift")
saveRDS(mixed_runs, file.path(out, "order_mixed.rds"))
