# Recount all policies and the fresh confirmation from saved counts.
# This also audits the two original policies and the frozen reference checks.
source("validation/pilot_results.R")
# The public questionnaire has six variants of each of four situations.
# The simulation assumes independent item effects, with no situation term.
va <- lme4::VerbAgg
items <- unique(va[c("item", "situ", "btype", "mode")])
stopifnot(nrow(items) == 24L, all(table(substr(items$item, 1, 2)) == 6),
          all((va$r2 == "Y") == (va$resp %in% c("perhaps", "yes"))))
run <- readRDS("validation/pilot_sensitivity.rds")
stopifnot(identical(run$choices[, "fitted"], pilots$fitted),
          identical(run$choices[, "both"], pilots$both),
          identical(colnames(run$choices), names(run$rules)))

# Treatment coding gives the self condition an additional slope variance
# and twice the intercept-slope covariance. Integrate over a standard normal.
cc <- run$cases
z <- pilots[cc$i, ]
item <- ifelse(cc$key %in% c("reference", "fixed_reference"), 1.0256,
  z$item_sd * ifelse(cc$key %in% c("item", "half_item", "joint", "half_joint"), 1.25, 1))
person <- ifelse(cc$key %in% c("person", "half_person", "joint", "half_joint"), 1.25, 1)
effect <- ifelse(cc$key %in% c("fixed", "fixed_reference"), -10,
  z$effect * ifelse(cc$key %in% c("half", "half_item", "half_person", "half_joint"), .5, 1))
average <- function(mu, variance) integrate(function(x) dnorm(x) * plogis(mu + sqrt(variance) * x),
  -Inf, Inf, rel.tol = 1e-11)$value
v <- item^2 + (person * z$subj_sd)^2
v_self <- v + person^2 * (z$slope_sd^2 + 2 * z$correlation * z$subj_sd * z$slope_sd)
max_error <- max(abs(c(mapply(average, cc$eta_other, v) - cc$other,
                       mapply(average, cc$eta_self, v_self) - cc$self)))
stopifnot(!anyDuplicated(cc[c("i", "key")]), max_error < 1e-7,
  max(tapply(cc$other, cc$i, function(x) diff(range(x)))) < 1e-10,
  max(abs(c(cc$item_sd - item, cc$subj_sd - person * z$subj_sd,
            cc$slope_sd - person * z$slope_sd, cc$rho - z$correlation))) < 1e-7,
  max(abs(100 * (cc$self - cc$other) - effect)) < 1e-7)

extra <- run$extra
case_id <- match(paste(extra$i, extra$key), paste(cc$i, cc$key))
stopifnot(!anyNA(case_id), length(unique(case_id)) == nrow(cc),
          max(abs(extra$effect - effect[case_id])) < 1e-7)
tab <- rbind(transform(study$fitted, key = "base"), transform(study$half, key = "half"), extra)
lower <- vapply(0:64, function(k) wilson(k, 64L)[1], 0)
stopifnot(!anyDuplicated(tab[c("i", "design", "key")]), all(tab$hits <= tab$valid),
  all(tab$valid <= 64), all(tab$hits >= 0), all(tab$hits == round(tab$hits)),
  all(tab$seed == 763000L + 10L * tab$i + match(tab$design, ids)),
  all(pilots$status[tab$i] == "ok"), max(abs(tab$lower - lower[1 + tab$hits])) < 1e-10,
  all(tab$pass == (tab$hits >= 58 & tab$valid >= .9 * 64)),
  identical(which(lower >= .80) - 1L, 58:64))

# Reconstruct by reducing a three-dimensional array of screen outcomes.
# Each rejected candidate must have an observed failure. Missing cells alone
# cannot reject one, and selected candidates need every required cell.
passed <- array(NA, c(nrow(pilots), length(ids), length(unique(tab$key))),
  dimnames = list(NULL, ids, unique(tab$key)))
passed[cbind(tab$i, match(tab$design, ids), match(tab$key, unique(tab$key)))] <- tab$hits >= 58
for (rule in names(run$rules)) {
  ok <- apply(passed[, , run$rules[[rule]], drop = FALSE], 1:2, all)
  j <- match(run$choices[, rule], ids, nomatch = length(ids) + 1L)
  before <- col(ok) < j & pilots$status == "ok"
  stopifnot(all(!ok[before]), all(ok[col(ok) == j]),
    identical(unname(apply(ok, 1, function(row) ids[which(row)[1]])), run$choices[, rule]))
}

# Independently recount width and joint attainment. These runs were never
# used to decide which allocation a pilot would select.
w <- run$width
stopifnot(identical(w$design, ids), all(w$seed == 774300L + 1:3),
          all(w$nsim == 1024L), all(w$width_limit_pp == 15),
          all(w$n_trials_scheduled == reference$scheduled),
          all(abs(w$prob_diff_true_pp + 10) < 1e-7),
          all(w$k_joint == w$nsim * w$joint_prob), all(w$joint_prob <= w$aipe_prob),
          all(w$joint_prob <= w$power), all(w$aipe_prob <= w$valid_rate))
check_bounds <- function(rate, n, lo, hi) {
  k <- round(n * rate)
  stopifnot(max(abs(k - n * rate)) < 1e-8,
            max(abs(mapply(wilson, k, n) - rbind(lo, hi))) < 1e-10)
  k
}
width_table <- with(w, data.frame(design, seed, nsim, n_valid, width_limit_pp, ci_width_mean,
  narrow = check_bounds(aipe_prob, nsim, aipe_mc_lo, aipe_mc_hi),
  aipe_prob, aipe_mc_lo, aipe_mc_hi,
  both = check_bounds(joint_prob, nsim, joint_mc_lo, joint_mc_hi),
  joint_prob, joint_mc_lo, joint_mc_hi))

# Compare the same pilots, including ineligible pilots and empty searches.
# Keep the performance estimates conditional on an allocation being selected.
cohorts <- split(cbind(pilots, run$choices[, setdiff(names(run$rules), names(pilots))]), pilots$group)
compare <- function(z, rule) {
  selected <- !is.na(z[[rule]])
  j <- match(z[[rule]][selected], ids)
  old <- if (rule %in% c("half_item", "half_person", "crossed")) "both" else
    if (rule == "fixed_crossed") "fixed_effect" else "fitted"
  change <- as.integer(selected) - as.integer(!is.na(z[[old]]))
  miss <- function(x) x %in% reference$design[reference$status == "fail"]
  pass <- function(x) x %in% reference$design[reference$status == "pass"]
  delta <- as.integer(miss(z[[rule]])) - as.integer(miss(z[[old]]))
  avg <- function(x) if (length(j)) mean(x[j]) else NA_real_
  cbind(summarize_policy(z, rule), no_selection = sum(!selected),
    null_given_selection = avg(reference$null_hits / reference$attempts),
    coverage_given_selection = avg(reference$covered / reference$planned_valid),
    mean_width_given_selection = avg(w$ci_width_mean),
    narrow_given_selection = avg(w$aipe_prob), joint_given_selection = avg(w$joint_prob),
    comparator = old, selection_difference = mean(change), selection_mcse = sd(change)/sqrt(nrow(z)),
    miss_difference = mean(delta), miss_mcse = sd(delta)/sqrt(nrow(z)),
    missed_to_none = sum(miss(z[[old]]) & !selected),
    missed_to_pass = sum(miss(z[[old]]) & pass(z[[rule]])),
    pass_to_none = sum(pass(z[[old]]) & !selected))
}
policies <- do.call(rbind, lapply(cohorts, function(z)
  do.call(rbind, lapply(names(run$rules), function(rule) compare(z, rule)))))
stopifnot(with(policies, all(selected + no_selection == pilots)),
          with(policies, all(below + unresolved + meets_power == selected)),
          all(policies$selected[policies$rule %in% c("fitted", "both")] == results$selected))

# Check the chosen candidate on fresh streams. Keep these counts separate
# from the original pilot scores and from the 1,024-draw comparisons.
audit_confirmation <- function(test, seed, multiplier) {
  original <- attr(study$validation[[3]], "validation_settings")$spec$dgp
  g <- attr(test, "validation_settings")$spec$dgp
  cfg <- attr(test, "validation_settings")
  s <- summary(test)
  stopifnot(identical(test$condition, c("null", "planned")), cfg$null_verified,
    cfg$criterion == "joint", cfg$spec$ci_width == 15, cfg$power_min == .80,
    cfg$failure_policy == "effective", cfg$mc_conf_level == .95,
    identical(g$target_cell_probs, original$target_cell_probs),
    isTRUE(all.equal(g$Sigma_subj, original$Sigma_subj)),
    isTRUE(all.equal(g$tau_item, original$tau_item * multiplier)),
    cfg$spec$prob_se_method == "joint_delta", cfg$spec$analysis_re == "maximal",
    cfg$spec$engine == "bayes_laplace",
    identical(cfg$limits, c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075)),
    s$n_subj == 80, s$n_item == 120, s$seed == seed, all(test$nsim == 6400L),
    abs(test$true_target[1]) < 1e-7, abs(test$true_target[2] + 10) < 1e-7,
    all(test$joint_attainment <= pmin(test$detection, test$width_attainment)))
  counts <- with(test, data.frame(condition, nsim, n_valid,
    hits = check_bounds(detection, nsim, detection_lo, detection_hi),
    covered = check_bounds(coverage, n_valid, coverage_lo, coverage_hi),
    narrow = check_bounds(width_attainment, nsim, width_attainment_lo, width_attainment_hi),
    joint = check_bounds(joint_attainment, nsim, joint_attainment_lo, joint_attainment_hi)))
  passed <- with(test, joint_attainment_lo[2] >= .8 && detection_hi[1] <= .075 &&
                 coverage_lo[2] >= .925 && all(n_valid / nsim >= .90))
  failed <- with(test, joint_attainment_hi[2] < .8 || detection_lo[1] > .075 ||
                 coverage_hi[2] < .925 || any(n_valid / nsim < .90))
  stopifnot(s$decision == (if (passed) "meets_limits" else if (failed) "revise" else "hold"))
  data.frame(seed, item_sd = unname(g$tau_item), multiplier, counts, decision = s$decision,
    test[c("detection", "detection_lo", "detection_hi", "coverage", "coverage_lo", "coverage_hi",
           "width_attainment", "width_attainment_lo", "width_attainment_hi",
           "joint_attainment", "joint_attainment_lo", "joint_attainment_hi")])
}
confirmation <- rbind(
  audit_confirmation(readRDS("validation/pilot_confirmation.rds"), 774401L, 1),
  audit_confirmation(readRDS("validation/pilot_stress.rds"), 774402L, 1.25))
print(confirmation, digits = 5)

# Isolate the finite simulation budget for one candidate, assuming every
# interval is valid and its per-attempt detection probability is exactly .84.
budgets <- c(64L, 256L, 1024L)
hits <- ceiling(.8 * budgets + qnorm(.975) * sqrt(.8 * .2 * budgets))
stopifnot(all(mapply(wilson, hits, budgets)[1, ] >= .8),
          all(mapply(wilson, hits - 1, budgets)[1, ] < .8))
print(data.frame(budgets, hits, pass_at_84 = pbinom(hits - 1, budgets, .84, lower.tail = FALSE)))
print(c(extra_screens = nrow(extra), valid = sum(extra$valid), cases = nrow(cc),
        max_probability_error = max_error))
print(width_table, digits = 4)
print(policies[c("people", "items", "rule", "selected", "below", "meets_power")])
write.csv(policies, "validation/pilot_sensitivity.csv", row.names = FALSE)
write.csv(width_table, "validation/pilot_precision.csv", row.names = FALSE)
write.csv(confirmation, "validation/pilot_confirmation.csv", row.names = FALSE)
