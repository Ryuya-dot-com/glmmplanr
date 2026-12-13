# Run from the package root with the matching glmmplanr installed.
# Rscript --vanilla validation/transition_study.R [output-directory]
# Research comparison of direct logit coefficients only. Augmented fits use
# the package's internal Laplace solver with a separate workspace per X.
if (!"package:glmmplanr" %in% search()) library(glmmplanr)
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else "validation"
n <- 4096L
ref <- parameter_reference("3afc")
profiles <- data.frame(
  allocation = c("run_limit", "position", rep("balanced", 4)),
  order_seed = c(rep(2026L, 5), 2027L),
  shift = c(.4, .4, .4, 0, -.4, .4)
)
arms <- expand.grid(profile = seq_len(nrow(profiles)), planned = c(FALSE, TRUE))
arms$seed <- 883400L + seq_len(nrow(arms))
methods <- c("restudy", "retrieval")
models <- c("omitted", "previous", "pair")
run_arm <- function(i) {
  a <- arms[i, ]
  p <- profiles[a$profile, ]
  d <- design_crossed(list(method = methods), order_seed = p$order_seed,
    position_balance = TRUE, transition_balance = p$allocation == "balanced",
    max_run = if (p$allocation == "run_limit") 2L)
  s <- generate_design_schedule(d, 48, 24)
  h <- matrix(c(0, p$shift, 0, 0), 2, dimnames = list(methods, methods))
  g <- calibrate_dgp(d, c(.60,.70), ref$chance, ref$subj_sd, ref$item_sd,
    corr_structure = 0, trial_process = trial_process(carryover = h))
  sp <- specify_target(g, "method", "logit", prob_se_method = "joint_delta")
  base <- glmmplanr:::prepare_cpp_schedule_cache(sp, s)
  tr <- s$trials
  stopifnot(all(tr$trial_position == rep(1:24, 48)), all(check_order(s)$position == 24),
            all(g$Sigma_subj[-1] == 0), all(g$Sigma_item[-1] == 0),
            sp$analysis_re == "intercept_only", base$eff_idx == 2L)
  # Independently construct the two analysis variables. Starts have no
  # predecessor. Neither model receives the simulated shift magnitude.
  B <- tr$method == "retrieval"
  previous <- as.numeric(tr$trial_position > 1L & c(FALSE, head(B, -1)))
  pair <- previous * (!B)
  stopifnot(all(base$adjustments$shift == p$shift * pair),
            sum(pair) == check_order(s)$transitions["retrieval","restudy"])
  if (p$allocation == "balanced") stopifnot(all(check_order(s)$transitions == 276))
  beta <- if (a$planned) sp$true_beta else 0
  base$mu_trial <- as.numeric(g$beta[1]) + beta * (B - .5)
  if (a$planned) stopifnot(max(abs(base$mu_trial - g$mu_cells[tr$cell_id])) < 1e-9)
  X <- base$X_full
  fitters <- lapply(list(X, cbind(X, previous), cbind(X, pair)), function(x) {
    stopifnot(qr(x)$rank == ncol(x))
    cache <- base
    cache$X_full <- x
    cache$ws_env <- new.env(parent = emptyenv())
    ws <- glmmplanr:::get_cached_cpp_ws(cache, "intercept_only")
    function(y) {
      f <- glmmplanr:::run_cpp_glmm_core(y, x, cache$s_idx0_full, cache$Z_int, cache$ns,
        cache$i_idx0_full, cache$Z_int, cache$ni, integer(), cache$Z_empty, 0L,
        ref$chance, 0L, TRUE, sp, FALSE, cache$eff_idx, ws_ptr = ws)
      if (!isTRUE(f$converged)) return(rep(NA_real_,3))
      c(f$est, f$se, f$beta_full[3])
    }
  })
  result <- glmmplanr:::with_rng_stream(a$seed, replicate(n, {
    y <- glmmplanr:::simulate_fast_y_keep(base)$y
    vapply(fitters, function(f) f(y), numeric(3))
  }))
  dimnames(result) <- list(c("estimate","se","extra"), models, NULL)
  list(target = beta, ba = sum(pair), id = s$schedule_id, estimates = result)
}
fits <- parallel::mclapply(seq_len(nrow(arms)), run_arm,
  mc.cores = if (.Platform$OS.type == "windows") 1L else 4L, mc.set.seed = FALSE)
stopifnot(all(vapply(fits, function(f) is.list(f) && dim(f$estimates)[3] == n, TRUE)))
saveRDS(list(profiles = profiles, arms = arms, fits = fits),
        file.path(out, "transition_study.rds"))
