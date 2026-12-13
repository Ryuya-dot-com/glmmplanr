# Recount the saved studies and replay the first eight draws per arm.
# Rscript --vanilla validation/transition_results.R [output-directory]
if (!"package:glmmplanr" %in% search()) library(glmmplanr)
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else "validation"
x <- readRDS("validation/transition_study.rds")
ref <- parameter_reference("3afc")
stopifnot(nrow(x$profiles) == 6L, length(x$fits) == 12L,
          identical(x$arms$seed, 883401:883412))
# Reconstruct guesses, crossed intercepts, time ordering, and response
# probabilities without the simulation cache. Replay through the same
# solver without the cached workspace. This tests wiring, not the solver.
for (i in seq_along(x$fits)) {
  f <- x$fits[[i]]
  a <- x$arms[i, ]
  p <- x$profiles[a$profile, ]
  d <- design_crossed(list(method = c("restudy","retrieval")),
    order_seed = p$order_seed, position_balance = TRUE,
    max_run = if (p$allocation == "run_limit") 2, transition_balance = p$allocation == "balanced")
  s <- generate_design_schedule(d, 48, 24)
  t <- s$trials
  g <- calibrate_dgp(d, c(.60,.70), ref$chance, ref$subj_sd, ref$item_sd, corr_structure = 0)
  sp <- specify_target(g, "method", "logit", prob_se_method = "joint_delta")
  stopifnot(f$id == s$schedule_id, f$target == if (a$planned) sp$true_beta else 0,
            identical(dim(f$estimates), c(3L,3L,4096L)), all(is.finite(f$estimates[1:2,,])),
            all(f$estimates[2,,] > 0), all(is.finite(f$estimates[3,2:3,])))
  method <- as.integer(t$method == "retrieval")
  previous <- as.vector(rbind(0L, matrix(method, 24, 48)[1:23, ]))
  pair <- previous * (1L - method)
  stopifnot(sum(pair) == f$ba, f$ba == c(426,293,276,276,276,276)[a$profile])
  X <- cbind(1, method - .5)
  predictors <- list(X, cbind(X, previous), cbind(X, pair))
  Z <- matrix(1, nrow(t), 1)
  set.seed(a$seed, "Mersenne-Twister", "Inversion", "Rejection")
  for (j in 1:8) {
    u <- rnorm(2*48)[1:48] * ref$subj_sd
    v <- rnorm(2*24)[1:24] * ref$item_sd
    eta <- g$beta[1] + f$target * (method - .5) + u[t$subj_id] + v[t$item_id] + p$shift * pair
    y <- rbinom(length(eta), 1, (1 + 2 * plogis(eta))/3)
    for (k in 1:3) {
      b <- glmmplanr:::run_cpp_glmm_core(y, predictors[[k]], t$subj_id - 1L, Z, 48L,
        t$item_id - 1L, Z, 24L, integer(), matrix(0,nrow(t),0), 0L,
        1/3, 0L, TRUE, sp, FALSE, 2L)
      stopifnot(b$converged, isTRUE(all.equal(unname(f$estimates[,k,j]),
        unname(c(b$est,b$se,b$beta_full[3])), tolerance = 1e-9)))
    }
  }
}
cat("Replayed 288 fits with a separate generator and uncached solver calls.\n")

# Hold the two previous screening choices and the reference .05 fixed.
bounds <- function(events) {
  ci <- prop.test(sum(events), length(events), correct = FALSE)$conf.int
  c(mean(events), ci[1], ci[2])
}
score <- function(profile, model, alpha) {
  arm <- function(planned) x$fits[[which(x$arms$profile == profile & x$arms$planned == planned)]]
  h0 <- arm(FALSE)
  h1 <- arm(TRUE)
  stopifnot(identical(h0$id, h1$id))
  detect <- function(h, method) {
    b <- h$estimates[,method,]
    2 * pnorm(-abs(b[1,] / b[2,])) < alpha
  }
  fp <- detect(h0, model)
  power <- detect(h1, model)
  b <- h1$estimates[,model,]
  coverage <- abs(b[1,] - h1$target) <= qnorm(.975) * b[2,]
  F <- bounds(fp)
  P <- bounds(power)
  C <- bounds(coverage)
  # Same responses for all models within each arm.
  contrast <- function(h) as.integer(detect(h, "pair")) - detect(h, "omitted")
  data.frame(x$profiles[profile,], transitions_BA = h0$ba, model, alpha,
    n_per_arm = length(fp), null_hits = sum(fp), planned_hits = sum(power),
    covered = sum(coverage), fpr = F[1], fpr_lo = F[2], fpr_hi = F[3],
    power = P[1], power_lo = P[2], power_hi = P[3],
    coverage = C[1], coverage_lo = C[2], coverage_hi = C[3],
    null_bias = mean(h0$estimates[1,model,]), planned_bias = mean(b[1,]) - h1$target,
    mean_extra = mean(b[3,]), ratio = (1 - P[1])/F[1], loss = 2 * F[1] + .5 * (1-P[1]),
    meets_limits = F[3] <= .075 && P[2] >= .8 && C[2] >= .925,
    pair_minus_omitted_fpr = mean(contrast(h0)), fpr_diff_mcse = sd(contrast(h0))/sqrt(length(fp)),
    pair_minus_omitted_power = mean(contrast(h1)), power_diff_mcse = sd(contrast(h1))/sqrt(length(power)))
}
grid <- expand.grid(profile = 1:6, model = c("omitted","previous","pair"),
                    alpha = c(.05,.018,.012), stringsAsFactors = FALSE)
res <- do.call(rbind, Map(score, grid$profile, grid$model, grid$alpha))
write.csv(res, file.path(out, "transition_summary.csv"), row.names = FALSE, na = "")
print(res[res$model == "pair" | (res$alpha == .05 & res$allocation == "balanced" &
                 res$shift == .4 & res$order_seed == 2026),
         c("allocation","shift","order_seed","model","alpha","fpr","power","coverage","meets_limits")])
