# Run from the repository root with the built candidate installed.
# Rscript --vanilla validation/check_help_examples.R
library(glmmplanr)
options(warn = 2, sass.cache = FALSE)

# The usage check in R CMD check sees "...", but readers rely on the complete
# signatures in the mode-specific sections. Compare even unevaluated defaults.
check_modes <- function() {
  db <- tools::Rd_db("glmmplanr")
  sections <- function(x) {
    if (identical(attr(x, "Rd_tag"), "\\preformatted")) return(paste(x, collapse = ""))
    if (is.list(x)) unlist(lapply(x, sections), use.names = FALSE)
  }
  for (wrapper in c("plan_control", "reference_data", "dgp_from", "evaluate_design",
                    "plan_rasch", "convert_scale")) {
    fn <- getExportedValue("glmmplanr", wrapper)
    # Each wrapper chooses an implementation with select_mode(key, list(...), ...).
    route <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
      is.call(x[[3L]]) && identical(x[[3L]][[1L]], as.name("select_mode")),
      as.list(body(fn)))
    stopifnot(length(route) == 1L)
    selector <- route[[1L]][[3L]]
    modes <- as.list(selector[[3L]])[-1L]
    blocks <- sections(db[[paste0(wrapper, ".Rd")]])
    seen <- character()
    for (block in blocks) {
      call <- str2lang(block)
      key <- call[[2L]]
      stopifnot(identical(call[[1L]], as.name(wrapper)),
                names(call)[2L] == as.character(selector[[2L]]), key %in% names(modes))
      seen <- c(seen, key)
      documented <- str2lang(paste0(sub("^[^(]*", "function", block), " NULL"))[[2L]][-1L]
      actual <- formals(get(as.character(modes[[key]]), envir = environment(fn)))
      if (!identical(as.list(documented), as.list(actual))) {
        stop(wrapper, " (", key, "): signature differs from ", modes[[key]])
      }
    }
    stopifnot(identical(sort(seen), sort(names(modes))))
    message(wrapper, " matched: ", toString(seen))
  }
}
check_modes()

# Execute the installed code, including examples reused by other topics.
run <- function(topic) {
  e <- new.env(parent = globalenv())
  invisible(capture.output(example(topic, package = "glmmplanr",
    character.only = TRUE, local = e, echo = FALSE, ask = FALSE)))
  e
}

local({
  x <- run("prob_range_to_sd")
  logits <- log((x$bounds - 1/3) / (1 - x$bounds))
  stopifnot(abs(x$sigma - diff(logits) / (2 * qnorm(.975))) < 1e-12,
    max(abs(convert_scale(to = "range", sd = x$sigma, intercept = mean(logits),
                          chance = 1/3) - x$bounds)) < 1e-12,
    all(abs(convert_scale(to = "range", sd = 0, chance = 1/3) - 2/3) < 1e-12))
  study <- run("study_reference")
  terms <- coef(study$g)
  terms["mapping2:training2"] <- log(.62) / 2
  stopifnot(isTRUE(all.equal(terms, coef(study$scenarios$half))))
  x <- run("plan_control")
  stopifnot(summary(x$spec, nsim = 20)$bootstrap_refits == 360L)

  x <- run("update_planning")
  keep <- setdiff(names(x$plan$verified), "preference_score")
  stopifnot(identical(x$plan$verified[keep], x$revised$verified[keep]),
            x$revised$optimal$n_item == 16L)
  bank <- run("rasch_plan_methods")$bank
  n <- bank$item_summary$n_finite
  stopifnot(min(n) < max(n), max(n) == 8, all(summary(bank)$n_evaluable <= min(n)))
  # Two method pages use the examples from their respective constructors.
  fixed <- run("evaluate_design")
  stopifnot(identical(fixed$rates, summary(fixed$result)),
            all(fixed$rates$attempted == 3))
  invisible(capture.output(shown <- withVisible(print(fixed$result))))
  stopifnot(!shown$visible, identical(shown$value, fixed$result))
  val <- run("validate_design_point")$check
  invisible(capture.output(shown <- withVisible(print(val))))
  stopifnot(!shown$visible, identical(shown$value, val))
})

# Both codings recover the same two cell means from different baselines.
local({
  d <- design_crossed(list(learning = c("incidental", "instruction")))
  tr <- design_crossed(d$factors, contrast = "treatment")
  p <- c(incidental = .60, instruction = .70)
  stopifnot(
    isTRUE(all.equal(cell_probs_from_diffs(d, .65, c(learning = 10)), p)),
    isTRUE(all.equal(cell_probs_from_diffs(tr, .60, c(learning = 10)), p))
  )
  two <- design_crossed(list(A = c("A1", "A2"), B = c("B1", "B2")))
  stopifnot(
    isTRUE(all.equal(cell_contrast_weights(two, "A"),
      c(A1_B1 = -.5, A1_B2 = -.5, A2_B1 = .5, A2_B2 = .5))),
    isTRUE(all.equal(cell_contrast_weights(two, "A:B"),
      c(A1_B1 = 1, A1_B2 = -1, A2_B1 = -1, A2_B2 = 1)))
  )

  # A conditional effect multiplier acts on odds above the guessing floor.
  g <- calibrate_dgp(d, p, chance = 1/3, subj_sd = .8, item_sd = .6,
                     slope_sd_ratio = .35)
  half <- scenario_dgps(g, "learning", effect_multiplier = .5)[[1L]]
  odds_ratio <- function(model) {
    q <- predict(model, type = "conditional")
    odds <- (q - 1/3) / (1 - q)
    unname(odds[2] / odds[1])
  }
  stopifnot(
    isTRUE(all.equal(predict(g), p)),
    isTRUE(all.equal(c(unname(g$tau_subj[2]), unname(g$tau_item[2])), c(.28, .21))),
    isTRUE(all.equal(odds_ratio(half), sqrt(odds_ratio(g))))
  )

  # A testlet SD defaults only for calibration from marginal probabilities.
  nested <- design_crossed(d$factors, allocation = "testlet")
  n <- calibrate_dgp(nested, p, subj_sd = .8, item_sd = .6)
  stopifnot(nested$testlet_size == 4, n$tau_testlet[1] == .3,
    inherits(try(dgp_from_parameters(nested, coef(n), .8, .6), silent = TRUE), "try-error"))
})

# Compare attentive first-trial values with an independent row-wise calculation.
local({
  d <- design_crossed(list(learning = c("incidental", "instruction")),
                      order_seed = 2026, transition_balance = TRUE)
  s <- generate_design_schedule(d, 48, 24)
  stopifnot(all(check_order(s)$transitions == 276L))
  p <- c(incidental = .60, instruction = .70)
  g <- calibrate_dgp(d, p, chance = 1/3, subj_sd = 0, item_sd = 0,
                     trial_process = trial_process(linear = -.4, lapse = c(.01, .08)))
  w <- c(instruction = 1, incidental = -1)
  trial <- s$trials
  x <- (trial$trial_position - 1) / 23
  q <- p[as.character(trial$learning)]
  attentive <- 1/3 + (2/3) * plogis(qlogis((q - 1/3) / (2/3)) - .4 * x)
  lapse <- .01 + .07 * x
  y <- (1 - lapse) * attentive + lapse / 3
  gain <- mean(y[trial$learning == "instruction"]) - mean(y[trial$learning == "incidental"])
  stopifnot(
    max(abs(summary(g)$cell_diagnostics$quad_prob - p)) < 1e-9,
    inherits(try(predict(g, weights = w), silent = TRUE), "try-error"),
    inherits(try(predict(g, schedule = s), silent = TRUE), "try-error"),
    abs(predict(g, schedule = s, weights = w) - gain) < 1e-9,
    abs(gain - .10) > .001
  )
})

# Recover the global trial IDs omitted from shared list files, then score.
local({
  d <- design_crossed(list(method = c("A", "B")))
  s <- generate_design_schedule(d, 4, 4)
  folder <- tempfile()
  manifest <- export_schedule(s, path = folder, unit = "list")
  logs <- lapply(seq_len(nrow(manifest)), function(i) {
    log <- read.csv(file.path(folder, manifest$file[i]))
    stopifnot(!any(c("subj_id", "trial_id") %in% names(log)))
    log$subj_id <- manifest$subj_id[i]
    log[c("schedule_id", "subj_id", "trial_position")]
  })
  key <- c("schedule_id", "subj_id", "trial_position")
  rows <- merge(do.call(rbind, logs), s$trials[c(key, "trial_id")], by = key)
  rows$response <- ifelse(rows$trial_id == 1L, NA_integer_, 1L)
  answers <- data.frame(item_id = 1:4, correct_response = c(1L, 2L, 1L, 2L))
  scored <- score_schedule(s, rows, answers, response_keys = 1:3)
  stopifnot(identical(scored$trial_id, s$trials$trial_id), sum(is.na(scored$y)) == 1L,
            sum(scored$y == 1, na.rm = TRUE) == 7L)
})

local({
  # The handoff carries assumptions. yi and sei stay empty until data collection.
  x <- run("synthesis_effect")$effect
  stopifnot(all(x$weights[c("usual", "new")] == c(-1, 1)),
    x$unit == "percentage points", abs(x$assumed_value - 10) < 1e-6,
    is.na(x$handoff$yi), is.na(x$handoff$sei))
  p <- run("evaluate_prepost_design")$p
  stopifnot(all(abs(p$handoff$assumed_value - c(.6 * 12 + .4 * 2, 12)) < 1e-8),
    all(is.na(p$handoff$yi)), all(is.na(p$handoff$sei)),
    inherits(try(evaluate_design(type = "prepost", 24, 20, .4, c(.3, .42),
      c(.8, .82), nsim = 1, reporting = list(gain_numerator = "Post minus Pre")),
      silent = TRUE), "try-error"))
  if (requireNamespace("metafor", quietly = TRUE)) {
    m <- run("evaluate_meta_design")$pool
    mean_pp <- summary(m)$true_mean[summary(m)$condition == "planned"]
    # Symmetry gives E(p_B - p_A) = 2 E(p_B) - 1. The slope enters B with weight 1/2.
    sd_b <- sqrt(.4^2 + .3^2 + (.15 / 2)^2)
    z <- seq(-8, 8, by = .002)
    prob_b <- weighted.mean(plogis(m$spec$dgp$mu_cells["B"] + sd_b * z), dnorm(z))
    stopifnot(abs(m$effect$assumed_value - 10) < 1e-6, mean_pp < 10,
      abs(mean_pp - 100 * (2 * prob_b - 1)) < 1e-8)
    trials <- run("evaluate_prepost_meta_design")$pool$study_fits
    center <- ifelse(trials$condition == "null", 0, ifelse(trials$analysis == "pre0", 12, 8))
    spread <- ifelse(trials$analysis == "pre0", 6, .6 * 6)
    stopifnot(all(abs(abs(trials$truth_pp - center) - spread) < 1e-8))
    # The two nonzero stratum effects cancel after standardization.
    cancel <- evaluate_design(type = "prepost", 24, 20, .4, c(.3, .42), c(.8, .62), nsim = 1)
    pooled <- evaluate_design(type = "prepost_meta", cancel,
      data.frame(n_per_arm = c(24, 32, 24), n_item = c(16, 20, 20)), pre0_sd_pp = 6, nsim = 1)
    a <- subset(summary(pooled), condition == "planned" & analysis == "adjusted")
    stopifnot(nrow(a) == 1, abs(a$true_mean) < 1e-8, is.na(a$decision_status))
  }

  # Check the denominator when even a valid study interval is unavailable.
  s <- summary(run("evaluate_fixed_word_design")$direct)
  ok <- s$valid > 0
  stopifnot(all(abs(s$truth_pp[s$condition == "planned"] - 5) < 1e-8),
    all(s$covering_yield == s$covered / s$attempted),
    all(is.na(s$coverage[!ok])), all(s$coverage[ok] == s$covered[ok] / s$valid[ok]))

  # Even perfect recovery cannot put a 95% Wilson lower bound above 0.8 in ten studies.
  fixed <- run("plan_rasch_fixed_bank")$fb
  sampled <- run("plan_rasch_precision")$plan
  for (plan in list(fixed, sampled)) {
    joint <- subset(summary(plan), target == "joint")
    stopifnot(all(joint$attainment == joint$n_met / joint$nsim),
      all(joint$mc_lo <= joint$nsim / (joint$nsim + qnorm(.975)^2) + 1e-12),
      all(joint$decision != "pass"))
  }
  stopifnot(is.na(fixed$recommended_n_subj))

  # Reconstruct the interim interval from the allocated alpha and replay the decision.
  z <- run("analyze_sequential_look")
  bound <- z$plan$boundaries
  first <- z$decision
  stopifnot(abs(sum(bound$alpha) - z$spec$alpha) < 1e-12,
    first$n_used == 24 * 24, identical(first$decision, z$trial$history$decision[1]),
    isTRUE(all.equal(first$upper - first$lower, 2 * qnorm(1 - bound$alpha[1] / 2) * first$std_error)))

  # Count all scheduled presentations before dropout, and retain unused factor levels.
  grid <- run("optimize_correlation")$p
  d <- grid$designs
  stopifnot(all(d$per_participant == 24 * d$repeats),
    all(d$status[d$repeats == 2] == "fail"),
    setequal(grid$results$id, d$id[d$repeats == 1]), is.null(grid$optimal))
  visits <- run("repeated_schedule")$one
  stopifnot(all(table(visits$item_id) == 3), setequal(visits$trial_position, 1:24),
    nrow(unique(visits[c("item_id", "method")])) == 8)
  counts <- run("response_patterns")$counts
  stopifnot(setequal(counts$id[counts$pattern == "unobserved"], c("C", "D")))
})

local({
  target <- run("specify_target")
  with(target, {
    reverse <- specify_target(timed, "method", "prob",
      control = plan_control(stage = "target", contrast_weights = -week))
    stopifnot(abs(spec$true_effect_target - 10) < 1e-6,
      abs(weekly$true_effect_target - 8) < 1e-6,
      abs(reverse$true_effect_target + .08) < 1e-8,
      abs(100 * predict(timed, weights = cell_contrast_weights(timing, "method")) - 17) < 1e-6,
      weekly$ci_width == 12, weekly$ci_assurance == .90,
      summary(spec, nsim = 500)$bootstrap_refits == 0)
    # With a floor of 1/3, 4p1 - p2 must exceed zero even with both signs.
    weights <- c(incidental = 4, instruction = -1)
    ctl <- plan_control(stage = "target", contrast_weights = weights)
    width <- specify_target(dgp, "learning", "prob", criterion = "ci_width",
                            ci_width = 1.2, control = ctl)
    stopifnot(summary(width)$conditions == 1,
      inherits(try(specify_target(dgp, "learning", "prob", control = ctl),
        silent = TRUE), "try-error"))
  })
  work <- summary(run("summary.glmmplanr_spec")$spec, nsim = 500L)
  stopifnot(work$conditions == 2L, work$studies == 1000L, work$bootstrap_refits == 99000L)

  x <- run("stress_test_models")$comparison
  valid <- x$valid_rate > 0
  stopifnot(nrow(x) == 4L, all(x$power[!valid] == 0),
    all(is.na(x$conditional_power[!valid])),
    all(abs(x$power[valid] - x$valid_rate[valid] * x$conditional_power[valid]) < 1e-12))

  v <- run("compare_alpha")$v
  a <- compare_alpha(v, c(.025, .05, .10), beta_ratio = 4)
  stopifnot(all(a$estimation_level == .95), all(a$coverage == v$coverage[2L]),
    all(a$false_positive_hi > .075), !any(a$candidate))

  plans <- run("topup_verification")
  first <- plans$initial$verified
  fresh <- plans$more$verified
  stopifnot(all(first$nsim == 5L), all(first$decision_status == "indeterminate"),
    all(fresh$nsim == 40L), all(abs(fresh$mc_conf_level_used - .9875) < 1e-12))
  reranked <- update(plans$initial, action = "rerank", prefer = "fewer_items")
  stopifnot(!reranked$feasible, is.null(reranked$optimal_high_confidence),
    reranked$optimal$n_item == 16L, reranked$optimal$decision_status == "indeterminate")
})

message("Installed help examples and numerical checks passed.")
