# Audit the saved pilot choices and independent main-study estimates without refitting.
library(glmmplanr)
study <- readRDS("validation/pilot_selection.rds")
pilots <- study$pilots
ids <- with(study$candidates, paste(n, m, sep = "x"))
stopifnot(identical(names(study$validation), ids), study$inner == 64L,
  identical(pilots$group, rep(1:3, each = 96L)), identical(pilots$seed, 762000L + 1:288),
  all(pilots$n == c(24, 72, 72)[pilots$group]), all(pilots$m == c(24, 8, 24)[pilots$group]),
  all(pilots$status %in% c("fit_error", "singular", "conversion_failed", "wrong_direction", "ok")),
  all(pilots$effect[pilots$status == "wrong_direction"] >= 0))

# Recompute Wilson bounds via a separate implementation, not glmmplanr's helper.
wilson <- function(k, n) as.numeric(suppressWarnings(prop.test(k, n, correct = FALSE))$conf.int)
for (tab in list(study$fitted, study$half)) {
  lower <- vapply(tab$hits, function(k) wilson(k, study$inner)[1], 0)
  stopifnot(all(tab$i %in% seq_len(nrow(pilots))), !anyDuplicated(tab[c("i", "design")]),
    all(tab$hits <= tab$valid),
    all(tab$valid <= study$inner), max(abs(lower - tab$lower)) < 1e-10,
    all(tab$pass == (lower >= .80 & tab$valid >= .90 * study$inner)),
    all(tab$seed == 763000L + 10L * tab$i + match(tab$design, ids)))
}
# Explain the fitted-effect screen separately from the reference check.
screen <- pilots$status
for (i in seq_len(nrow(pilots))) {
  a <- study$fitted[study$fitted$i == i, ]
  b <- study$half[study$half$i == i, ]
  if (pilots$status[i] != "ok") {
    stopifnot(!nrow(a), !nrow(b), is.na(pilots$fitted[i]), is.na(pilots$both[i]))
    next
  }
  first <- a$design[a$pass][1]
  both <- b$design[b$pass][1]
  last <- if (is.na(both)) length(ids) else match(both, ids)
  stopifnot(pilots$effect[i] < 0, identical(a$design, ids[seq_len(last)]),
    identical(b$design, a$design[a$pass]), identical(first, pilots$fitted[i]),
    identical(both, pilots$both[i]), all(abs(a$effect - pilots$effect[i]) < 1e-7),
    all(abs(b$effect - pilots$effect[i] / 2) < 1e-7))
  if (!is.na(first)) {
    screen[i] <- "selected"
  } else {
    stopifnot(identical(a$design, ids), all(a$valid == study$inner))
    upper <- vapply(a$hits, function(k) wilson(k, study$inner)[2], 0)
    screen[i] <- if (all(upper < .80)) "all_below" else "indeterminate"
  }
}

reference <- do.call(rbind, lapply(study$validation, function(x) {
  s <- summary(x)
  cfg <- attr(x, "validation_settings")
  stopifnot(identical(cfg$spec, attr(study$validation[[1]], "validation_settings")$spec),
    identical(x$condition, c("null", "planned")), cfg$null_verified,
    cfg$failure_policy == "effective", cfg$mc_conf_level == .95, cfg$power_min == .8,
    all(x$nsim == 1024L), abs(s$true_target + 10) < 1e-7,
    identical(unname(cfg$limits[c("min_valid_rate","min_coverage","max_null_detection")]),
              c(.9, .925, .075)))
  counts <- round(c(x$detection * x$nsim, x$coverage[2] * x$n_valid[2]))
  ci <- mapply(wilson, counts, c(x$nsim, x$n_valid[2]))
  stopifnot(max(abs(ci - rbind(c(x$detection_lo, x$coverage_lo[2]),
                              c(x$detection_hi, x$coverage_hi[2])))) < 1e-10)
  status <- if (ci[1,2] >= .8) "pass" else if (ci[2,2] < .8) "fail" else "indeterminate"
  passed <- status == "pass" && ci[2,1] <= .075 && ci[1,3] >= .925 && all(x$valid_rate >= .9)
  stopifnot(s$target_status == status, (s$decision == "meets_limits") == passed)
  data.frame(design = paste(s$n_subj, s$n_item, sep = "x"), attempts = s$nsim,
    planned_valid = x$n_valid[2], null_valid = x$n_valid[1], hits = counts[2],
    null_hits = counts[1], covered = counts[3], rate = x$detection[2],
    lo = ci[1,2], hi = ci[2,2], null_hi = ci[2,1], coverage_lo = ci[1,3],
    status, decision = s$decision, scheduled = s$scheduled, seed = s$seed)
}))
stopifnot(identical(reference$design, ids), identical(reference$seed, c(614814L, 761012L, 761013L)))

# Main-study rates are common to every pilot that selects a given design.
# The outer unit is an independent pilot. Conditional means omit nonselections.
summarize_policy <- function(z, rule) {
  choice <- z[[rule]]
  selected <- !is.na(choice)
  r <- reference[match(choice[selected], ids), ]
  k <- sum(selected)
  n <- nrow(z)
  ci <- wilson(k, n)
  below <- sum(r$status == "fail")
  conditional <- if (k) wilson(below, k) else c(NA_real_, NA_real_)
  data.frame(people = z$n[1], items = z$m[1], rule, pilots = n,
    fit_excluded = sum(!z$status %in% c("ok", "wrong_direction")),
    wrong_direction = sum(z$status == "wrong_direction"),
    no_pass = sum(z$status == "ok" & !selected), selected = k,
    selection_lo = ci[1], selection_hi = ci[2],
    as.data.frame.list(setNames(tabulate(match(choice, ids), nbins = length(ids)), paste0("n_", ids))),
    below, unresolved = sum(r$status == "indeterminate"),
    meets_power = sum(r$status == "pass"), meets_all = sum(r$decision == "meets_limits"),
    below_given_selection = if (k) below / k else NA_real_,
    below_given_selection_lo = conditional[1], below_given_selection_hi = conditional[2],
    below_per_pilot = below / n,
    power_given_selection = if (k) mean(r$rate) else NA_real_,
    responses_given_selection = if (k) mean(r$scheduled) else NA_real_)
}
results <- do.call(rbind, lapply(split(pilots, pilots$group), function(z) {
  stopifnot(all(is.na(z$both) | !is.na(z$fitted)))
  change <- as.integer(!is.na(z$both)) - as.integer(!is.na(z$fitted))
  cbind(rbind(summarize_policy(z, "fitted"), summarize_policy(z, "both")),
    both_minus_fitted = mean(change), paired_mcse = sd(change) / sqrt(nrow(z)))
}))
stopifnot(with(results, all(fit_excluded + wrong_direction + no_pass + selected == pilots)),
          with(results, all(below + unresolved + meets_power == selected)))
if (sys.nframe() == 0L) {
  fitted <- results[results$rule == "fitted", ]
  screening <- cbind(fitted[c("people", "items")], as.data.frame.matrix(table(pilots$group, screen)))
  stopifnot(screening$selected == fitted$selected,
            screening$indeterminate + screening$all_below == fitted$no_pass,
            screening$singular == fitted$fit_excluded,
            screening$wrong_direction == fitted$wrong_direction)
  write.csv(screening, "validation/pilot_screening.csv", row.names = FALSE)
  write.csv(results, "validation/pilot_choices.csv", row.names = FALSE)
  write.csv(reference, "validation/pilot_reference.csv", row.names = FALSE)
  print(screening)
  print(reference, digits = 4)
  print(results, digits = 4)
}
