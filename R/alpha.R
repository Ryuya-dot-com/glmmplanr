#' Compare two-sided test thresholds at a fixed participant and item count
#'
#' Re-score the same estimates without refitting. Specify one objective before
#' screening. The ratio uses the simulated false-positive rate, which can
#' differ from nominal alpha. A relative cost alone does not define a ratio
#' of error probabilities. All bounds are pointwise Wilson intervals.
#'
#' @param object A complete [validate_design_point()] result for a power
#'   target with `limits` and `keep_estimates = TRUE`. Use a verified zero
#'   null and a nonzero planned effect. Specify the original alpha for the
#'   estimation interval, independently of the candidate test levels.
#'   A conditional coefficient from an ordinary logit fit to data with
#'   a positive guessing floor has no verified target here.
#' @param alpha Distinct nominal test levels between 0 and 0.5.
#' @param beta_ratio Positive target for beta divided by the false-positive
#'   rate. Minimize the absolute gap between beta and this multiple of the
#'   false-positive rate. A ratio is undefined at zero false positives.
#' @param cost_ratio Alternatively, loss of one false positive relative to
#'   one missed detection. Minimize the expected loss
#'   `prior_null * cost_ratio * false_positive + (1 - prior_null) * beta`
#'   for these two specific scenarios.
#' @param prior_null Prior probability of the null scenario, strictly between
#'   zero and one. Supply only with `cost_ratio`.
#' @return One row per nominal alpha in ascending order. `best_on_grid`
#'   minimizes the objective when valid fits suffice. `candidate` minimizes it
#'   among rows meeting the original validity, fixed-interval coverage,
#'   null upper bound and power lower bound requirements. Ties choose the
#'   smaller alpha. With no observed false positives the gap is still
#'   reported but the ratio is undefined and cannot yield a ratio candidate.
#'   All flags can be FALSE. `test_coverage` describes the
#'   planned intervals corresponding to each test. `coverage` uses the
#'   unchanged estimation level. Both use valid planned fits.
#' @details The original failure policy applies. Under effective detection,
#'   failed fits count as non-detections under both the null and the planned
#'   effect. A high failure rate can therefore depress the estimated rate of
#'   false positives. Under conditional detection, both rates use valid fits.
#'   For either policy check validity in both conditions.
#'   A grid optimum need not reach the requested ratio. Results are
#'   exploratory. Choose a level before collecting data and check it
#'   with independent simulation. Do not reuse the search as confirmation.
#' @examples
#' d <- design_crossed(list(method = c("A", "B")))
#' g <- calibrate_dgp(d, c(A = .45, B = .55), subj_sd = .6, item_sd = .5)
#' sp <- specify_target(g, "method", "logit")
#' # Illustrative limits and too few draws to confirm a threshold.
#' v <- validate_design_point(sp, 24, 16, nsim = 6, keep_estimates = TRUE,
#'   limits = c(min_valid_rate = .9, min_coverage = .925, max_null_detection = .075))
#' # Aim for a miss rate four times the simulated false-positive rate.
#' levels_checked <- compare_alpha(v, c(.025, .05, .10), beta_ratio = 4)
#' levels_checked[c("alpha", "false_positive", "power", "ratio", "best_on_grid", "candidate")]
#' # Six attempts cannot certify a false-positive rate at or below .075,
#' # even if none is observed. A grid minimum alone cannot justify a choice.
#' @export
compare_alpha <- function(object, alpha, beta_ratio = NULL, cost_ratio = NULL, prior_null = NULL) {
  if (!inherits(object, "glmmplanr_validation")) cli::cli_abort("Supply a fixed-design validation.")
  s <- attr(object, "validation_settings")
  summary(object) # Verifies the complete rows, settings and retained estimates.
  if (is.null(s$estimates) || is.null(s$limits) || s$criterion != "power")
    cli::cli_abort("Validate a power target with limits and keep_estimates = TRUE.")
  if (!isTRUE(s$null_verified) || !is.finite(object$true_target[2L]) ||
      isTRUE(s$zero_truth_verified[["planned"]]) ||
      (s$spec$scale == "logit" && s$spec$analysis_link == "logit" && s$spec$dgp$chance > 0))
    cli::cli_abort("A verified null and a nonzero planned effect on the analysis scale are required.")
  if (!is.numeric(alpha) || !is.null(dim(alpha)) || !length(alpha) || anyDuplicated(alpha) ||
      any(!is.finite(alpha) | alpha <= 0 | alpha >= .5 | 1 - alpha/2 == 1))
    cli::cli_abort("Use distinct, representable alpha values between 0 and 0.5.")
  positive <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x) && x > 0
  balance <- !is.null(beta_ratio)
  if (balance && (!positive(beta_ratio) || !is.null(cost_ratio) || !is.null(prior_null)) ||
      !balance && (!positive(cost_ratio) || !positive(prior_null) || prior_null >= 1))
    cli::cli_abort("Supply a positive beta_ratio or a positive cost_ratio with prior_null in (0, 1).")

  cond <- s$failure_policy == "conditional"
  denom <- if (cond) object$n_valid else object$nsim
  valid <- all(object$n_valid > 0 & object$valid_rate >= validation_min_valid(s))
  fits <- lapply(s$estimates, function(x) x[x$valid, , drop = FALSE])
  ok_coverage <- isTRUE(object$coverage_lo[2] >= s$limits[["min_coverage"]])
  rows <- lapply(sort(unname(alpha)), function(a) {
    z <- stats::qnorm(1 - a/2)
    hits <- vapply(fits, function(x) sum(abs(x$estimate) > z * x$std_error), 0L)
    ci <- vapply(1:2, function(i) wilson_mc_ci(hits[i], denom[i], s$mc_conf_level), numeric(2))
    rates <- ifelse(denom > 0, unname(hits) / denom, NA_real_)
    fp <- rates[1]
    power <- rates[2]
    beta <- 1 - power
    p <- fits$planned
    covered <- abs(p$estimate - object$true_target[2]) <= z * p$std_error
    score <- if (balance) abs(beta - beta_ratio * fp) else
      prior_null * cost_ratio * fp + (1 - prior_null) * beta
    data.frame(alpha = a, null_hits = hits[[1]], null_n = denom[1],
      false_positive = fp, false_positive_lo = ci[1,1], false_positive_hi = ci[2,1],
      planned_hits = hits[[2]], planned_n = denom[2], power,
      power_lo = ci[1,2], power_hi = ci[2,2], beta,
      beta_lo = 1 - ci[2,2], beta_hi = 1 - ci[1,2],
      ratio = if (isTRUE(fp > 0)) beta / fp else NA_real_,
      test_coverage = if (nrow(p)) mean(covered) else NA_real_,
      estimation_level = 1 - s$alpha, coverage = object$coverage[2],
      coverage_lo = object$coverage_lo[2], coverage_hi = object$coverage_hi[2],
      null_valid = object$n_valid[1], planned_valid = object$n_valid[2], nsim = object$nsim[2],
      valid_ok = valid, coverage_ok = ok_coverage,
      null_ok = isTRUE(ci[2,1] <= s$limits[["max_null_detection"]]),
      power_ok = isTRUE(ci[1,2] >= s$power_min), objective = score, row.names = NULL)
  })
  out <- do.call(rbind, rows)
  best <- function(eligible) {
    i <- which(eligible & is.finite(out$objective))
    seq_len(nrow(out)) %in% i[which.min(out$objective[i])]
  }
  out$best_on_grid <- best(valid)
  out$candidate <- best(out$valid_ok & out$coverage_ok & out$null_ok & out$power_ok &
                        (!balance | is.finite(out$ratio)))
  attr(out, "objective") <- list(beta_ratio = beta_ratio, cost_ratio = cost_ratio, prior_null = prior_null)
  out
}
