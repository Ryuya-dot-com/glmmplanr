# Share the multiplicity adjustment with the final decisions.
range_tail <- function(mc_conf_level, rows) (1 - mc_conf_level) / (4 * rows)

range_best_case <- function(s, tail) {
  ceiling(log(tail) / max(log(s$power_min), log(s$min_valid_rate), log1p(-s$max_error)))
}

# Check the quantile itself as well as its predecessor. At an exact
# boundary the upper bound is allowed to equal the cap.
range_error_limit <- function(n, cap, tail) {
  k <- stats::qbinom(tail, n, cap)
  k - (range_bounds(k, n, tail)$hi > cap)
}

range_min_count <- function(n, minimum, tail) {
  k <- stats::qbinom(tail, n, minimum, lower.tail = FALSE)
  k + (range_bounds(k, n, tail)$lo < minimum)
}

# For fixed k the probability of <= k errors decreases with n. Only the
# first n allowing each new k can be the first qualifying budget. Invert
# the waiting time to error k + 1, then check the discrete boundary.
range_required_n <- function(p, cap, tail, probability, limit) {
  found <- rep(NA_real_, length(p))
  found[p >= cap] <- Inf
  if (all(!is.na(found))) return(found)
  last <- range_error_limit(limit, cap, tail)
  start <- 0
  while (start <= last && anyNA(found)) {
    k <- seq.int(start, min(start + 1023, last))
    n <- k + 1 + stats::qnbinom(tail, k + 1, cap, lower.tail = FALSE)
    n <- n + (stats::pbinom(k, n, cap) > tail) -
      (stats::pbinom(k, n - 1, cap) <= tail)
    for (i in which(is.na(found))) {
      ok <- which(n <= limit & stats::pbinom(k, n, p[i]) >= probability)
      if (length(ok)) found[i] <- n[ok[1L]]
    }
    start <- start + length(k)
  }
  found
}

range_preview <- function(a, scenarios, s, assumed_error, check_probability, max_nsim) {
  m <- nrow(scenarios)
  levels <- c(if (s$goal != "equivalence") c(difference = unname(s$alpha)),
              if (s$goal != "difference") c(equivalence = unname(s$equivalence_alpha)))
  nominal <- is.null(assumed_error)
  if (nominal) assumed_error <- unique(unname(levels))
  if (!is.numeric(assumed_error) || !is.null(dim(assumed_error)) ||
      !length(assumed_error) || any(!is.finite(assumed_error)) ||
      any(assumed_error < 0 | assumed_error > 1))
    cli::cli_abort("Supply one or more probabilities in [0, 1] for {.arg assumed_error}.")
  if (!is.numeric(check_probability) || !is.null(dim(check_probability)) ||
      length(check_probability) != 1L || !is.finite(check_probability) ||
      check_probability <= range_tail(s$mc_conf_level, m) || check_probability >= 1)
    cli::cli_abort("{.arg check_probability} must exceed the largest verification tail area and be below one.")
  max_nsim <- validate_positive_int(max_nsim, "max_nsim")
  n <- s$nsim_verify
  cap <- s$max_error
  costs <- lapply(unique(c(1L, nrow(a))), function(k) {
    rows <- as.double(k) * m
    tail <- range_tail(s$mc_conf_level, rows)
    allowed <- range_error_limit(n, cap, tail)
    required <- range_required_n(assumed_error, cap, tail, check_probability, max_nsim)
    data.frame(retained = k, points = m, tail = tail,
      screen_fits = as.double(nrow(a)) * m * s$nsim, verification_fits = rows * n,
      max_errors = allowed, max_observed_error = if (allowed >= 0) allowed / n else NA_real_,
      min_successes = range_min_count(n, s$power_min, tail),
      min_valid = range_min_count(n, s$min_valid_rate, tail),
      best_case_nsim = range_best_case(s, tail),
      assumed_error = unname(assumed_error),
      pass_probability = stats::pbinom(allowed, n, assumed_error),
      required_nsim = required)
  })
  out <- list(stage = "preview", allocations = a, scenarios = scenarios,
              levels = levels, nominal = nominal, check_probability = check_probability,
              max_nsim = max_nsim, budget = do.call(rbind, costs))
  range_result(out, s)
}

range_preview_report <- function(x) {
  s <- x$settings
  b <- x$budget
  first <- !duplicated(b$retained)
  levels <- c(if (s$goal != "equivalence") sprintf("two-sided difference %g", s$alpha),
              if (s$goal != "difference") sprintf("one-sided equivalence %g", s$equivalence_alpha))
  paste(c(
    sprintf("Preview only. No GLMM fits. Study levels (%s), error cap %g.",
            paste(levels, collapse = ", "), s$max_error),
    if (any(x$levels >= s$max_error))
      "At least one nominal level reaches or exceeds the cap. Actual error can differ.",
    if (length(s$missing_levels))
      sprintf("Exploratory defaults for %s. Specify these values to verify.", paste(s$missing_levels, collapse = ", ")),
    sprintf("%d allocations x %d points x %d simulations = %.0f screening fits.",
            nrow(x$allocations), nrow(x$scenarios), s$nsim, b$screen_fits[1]),
    sprintf("Independent verification at %g%% simultaneous confidence, %d simulations per point.",
            100 * s$mc_conf_level, s$nsim_verify),
    sprintf("%d retained, %.0f fits. %s",
            b$retained[first], b$verification_fits[first],
            ifelse(s$nsim_verify < b$best_case_nsim[first],
                   sprintf("Even perfect outcomes require %.0f per point.", b$best_case_nsim[first]),
                   sprintf("At most %d errors, at least %d successes and %d valid fits per applicable point.",
                           b$max_errors[first], b$min_successes[first], b$min_valid[first]))),
    if (x$nominal) "Assumed errors use nominal levels for illustration only.",
    sprintf("One error check including invalid fits. First budget reaching %g%% chance of passing", 100 * x$check_probability),
    sprintf("%d retained, assumed error %g, %.5g%% at %d simulations, first budget %s.",
            b$retained, b$assumed_error, 100 * b$pass_probability, s$nsim_verify,
            ifelse(is.na(b$required_nsim), paste("above", x$max_nsim),
                   ifelse(is.infinite(b$required_nsim), "unattainable at or above cap", b$required_nsim))),
    "Passing one check does not confirm a design. Check the exact budget as probabilities can dip between counts."
  ), collapse = "\n")
}
