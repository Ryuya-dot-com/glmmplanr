# Run from package root with the updated package installed or loaded.
if (!"package:glmmplanr" %in% search()) library(glmmplanr)

# Old result keys, tables and reports must remain readable.
archive <- c(readRDS("validation/effect_range.rds"),
             list(readRDS("validation/monaghan/effect_range.rds")),
             readRDS("validation/range_replay.rds")$results)
checked <- 0L
for (plan in archive) {
  stopifnot(identical(summary(plan), plan$candidates),
            nzchar(report_plan(plan, print_output = FALSE)))
  d <- summary(plan, details = TRUE)
  s <- plan$settings
  checks <- c(switch(s$goal, both = "joint_success", difference = "detection",
                     equivalence = "equivalence"),
              if (s$goal != "equivalence") "false_positive",
              if (s$goal != "difference") "false_equivalence", "valid_fit")
  stopifnot(nrow(d) == nrow(plan$candidates) * length(checks))
  for (id in seq_len(nrow(plan$candidates))) {
    a <- plan$candidates[id, ]
    rows <- d[d$n_subj == a$n_subj & d$n_item == a$n_item, ]
    stage <- if (id %in% plan$verification$id) "verification" else "screen"
    v <- plan[[stage]]
    level <- if (stage == "screen") s$mc_conf_level else
      1 - (1 - s$mc_conf_level) / (2 * nrow(v))
    v <- v[v$id == id, ]
    stopifnot(identical(rows$check, checks), all(rows$stage == stage),
              all(rows$allocation_status == a$status))
    for (i in seq_along(checks)) {
      r <- rows[i, ]
      valid <- r$check == "valid_fit"
      error <- r$check %in% c("false_positive", "false_equivalence")
      w <- if (valid) v else v[v$role == (if (error) r$check else "target"), ]
      count <- switch(r$check, detection = w$n_difference, equivalence = w$n_equivalent,
        joint_success = w$n_both, valid_fit = w$n_valid,
        false_positive = w$n_difference + w$nsim - w$n_valid,
        false_equivalence = w$n_equivalent + w$nsim - w$n_valid)
      j <- if (error) which.max(count) else which.min(count)
      ci <- binom.test(count[j], w$nsim[j], conf.level = level)$conf.int
      limit <- if (error) s$max_error else if (valid) s$min_valid_rate else s$power_min
      pass <- if (error) ci[2] <= limit else ci[1] >= limit
      fail <- if (error) ci[1] > limit else ci[2] < limit
      stopifnot(r$truth_pp == w$truth_pp[j], r$count == count[j], r$nsim == w$nsim[j],
                r$n_invalid == r$nsim - w$n_valid[j], r$rate == r$count / r$nsim,
                r$limit == limit, r$rule == (if (error) "maximum" else "minimum"),
                max(abs(ci - c(r$lo, r$hi))) < 1e-10,
                r$status == (if (pass) "pass" else if (fail) "fail" else "indeterminate"))
      checked <- checked + 1L
    }
  }
}
message(checked, " limiting checks verified from archived event counts.")

# Check all saved pointwise acceptance probabilities. No reference GLMM
# needs to be refitted and the archived source fingerprints stay unchanged.
limits <- read.csv("validation/default_limits.csv")
columns <- grep("^pass_per_1000_", names(limits), value = TRUE)
rates <- as.numeric(sub("pass_per_1000_", "", columns)) / 1000
settings <- unique(limits[c("goal", "n", "cap")])
pairs <- data.frame(n_subj = c(96, 120, 144, 168, 192), n_item = 32)
for (i in seq_len(nrow(settings))) {
  r <- settings[i, ]
  old <- archive[[r$goal]]$settings
  p <- plan_effect_range(old$spec$dgp, old$spec$effect_col, old$effect_range_pp,
    pairs, goal = r$goal, margin_pp = old$margin_pp, max_error = r$cap,
    nsim_verify = r$n, stage = "preview", assumed_error = rates,
    max_nsim = 10000L)
  b <- summary(p)
  ref <- subset(limits, goal == r$goal & n == r$n & cap == r$cap)
  for (j in seq_len(nrow(ref))) {
    rows <- b[b$retained == ref$survivors[j], ]
    stopifnot(nrow(rows) == length(rates),
              all(rows$max_errors == ref$allowed[j]),
              max(abs(rows$tail - ref$tail[j])) < 1e-12,
              max(abs(rows$pass_probability - unlist(ref[j, columns]))) < 1e-12)
    # Exhaustive integer scan independent of the waiting-time inversion.
    n <- seq_len(p$max_nsim)
    k <- qbinom(ref$tail[j], n, r$cap)
    k <- k - (qbeta(ref$tail[j], k + 1, n - k, lower.tail = FALSE) > r$cap)
    for (h in seq_along(rates)) {
      first <- which(pbinom(k, n, rates[h]) >= p$check_probability)[1L]
      if (rates[h] >= r$cap) {
        stopifnot(is.na(first), is.infinite(rows$required_nsim[h]))
      } else {
        stopifnot(isTRUE(all.equal(first, rows$required_nsim[h])))
      }
    }
  }
}
message(length(archive), " archived results, ", nrow(limits),
        " count limits and ", nrow(limits) * length(rates),
        " pass probabilities and first crossings checked.")
