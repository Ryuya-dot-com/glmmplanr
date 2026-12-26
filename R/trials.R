#' Model practice, fatigue, carryover and inattentive responses
#'
#' [calibrate_dgp()] calibrates attentive first-trial probabilities. On
#' subsequent trials the attentive predictor changes by
#' `linear * x + quadratic * x^2` plus any carryover shift. For attentive accuracy
#' \eqn{p} and lapse rate \eqn{l}, the probability correct is
#' \eqn{(1-l)p + lq}, where \eqn{q} is `lapse_prob`. A nonzero initial
#' lapse rate can change accuracy even on the first trial.
#' Positions count scheduled trials before
#' missingness. The fitted GLMM omits these mechanisms, so this evaluates
#' sensitivity to model misspecification. Logit targets remain attentive
#' coefficients. Probability targets use the scheduled positions within each
#' cell, integrating random effects for marginal targets. Validation calibrates
#' the probability null on that schedule. Check each proposed design.
#' With carryover, a zero direct coefficient can coexist with a nonzero
#' scheduled probability contrast. A missing response still counts as
#' exposure. Set the order for the phase being modelled. Test order alone
#' cannot represent transfer during earlier training.
#' @param linear,quadratic Finite logit coefficients.
#' @param position For `"relative"`, x runs from 0 to 1 within each person
#'   (zero for a single trial). For `"absolute"`, x counts preceding trials.
#' @param lapse Probability in [0,1), or first and last probabilities with
#'   linear interpolation over relative position.
#' @param lapse_prob Probability correct during a lapse, defaulting to the
#'   guessing floor when positive and 0.5 otherwise.
#' @param carryover Optional named vector of additive logit shifts by previous
#'   scheduled cell, or a matrix with previous cells in rows and current
#'   cells in columns. Use all names from `design$cells$cell_name` on
#'   each axis. The first trial of each person gets zero shift.
#' @param reset_by_block If TRUE, clear carryover at each block start.
#'   Position and lapse trends still span the session. See [check_order()].
#' @return A specification to pass as `trial_process` to [calibrate_dgp()].
#' @examples
#' # What happens to the 10-point gain if attention declines across the test?
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       order_seed = 42)
#' fatigue <- trial_process(linear = -.4, lapse = c(.01, .08))
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      trial_process = fatigue)
#' schedule <- generate_design_schedule(des, 48, 24)
#' w <- cell_contrast_weights(des, "learning")
#' # Average over scheduled positions, including lapses. Compare with 10 points.
#' 100 * predict(dgp, weights = w, schedule = schedule)
#' @export
trial_process <- function(linear = 0, quadratic = 0, position = c("relative","absolute"),
                          lapse = 0, lapse_prob = NULL, carryover = NULL, reset_by_block = FALSE) {
  finite <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
  if (!finite(linear) || !finite(quadratic)) cli::cli_abort("Supply finite linear and quadratic coefficients.")
  if (!is.numeric(lapse) || !is.null(dim(lapse)) || !length(lapse) %in% 1:2 ||
      any(!is.finite(lapse) | lapse < 0 | lapse >= 1)) cli::cli_abort("Supply one or two lapse rates in [0, 1).")
  if (!is.null(lapse_prob) && (!finite(lapse_prob) || lapse_prob < 0 || lapse_prob > 1))
    cli::cli_abort("lapse_prob must be a probability.")
  if (!rlang::is_bool(reset_by_block)) cli::cli_abort("reset_by_block must be TRUE or FALSE.")
  if (!is.null(carryover)) {
    named <- function(x) length(x) > 0L && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
    ok <- if (is.matrix(carryover)) {
      named(rownames(carryover)) && named(colnames(carryover)) &&
        setequal(rownames(carryover), colnames(carryover))
    } else is.null(dim(carryover)) && named(names(carryover))
    if (!ok || !is.numeric(carryover) || any(!is.finite(carryover)))
      cli::cli_abort("Use a finite carryover vector or square matrix with unique cell names on each axis.")
  }
  structure(list(linear = linear, quadratic = quadratic, position = match.arg(position),
                 lapse = rep_len(lapse, 2), lapse_prob = lapse_prob, carryover = carryover,
                 reset_by_block = reset_by_block), class = "glmmplanr_trial_process")
}

trial_description <- function(dgp) {
  p <- dgp$trial_process
  text <- sprintf(paste("Calibration refers to attentive responses on trial one.",
                "The generating model adds %g x + %g x^2 (%s position), with lapse rates %g to %g",
                "and success probability %g during lapses. The fitted model omits these mechanisms."),
          p$linear, p$quadratic, p$position, p$lapse[1], p$lapse[2], lapse_success(dgp))
  h <- p$carryover
  if (is.null(h)) return(text)
  labels <- if (is.matrix(h)) as.vector(outer(rownames(h), colnames(h), paste, sep = " to ")) else names(h)
  paste(text, "Carryover logit shifts by previous scheduled cell",
        paste0("(", paste(sprintf("%s = %g", labels, h), collapse = ", "), ")."),
        if (p$reset_by_block) "Carryover resets each block." else "Carryover continues across blocks.")
}

previous_cell <- function(tr, reset_by_block) {
  ix <- order(tr$subj_id, tr$trial_position)
  prev <- rep(NA_integer_, nrow(tr))
  now <- ix[-1L]
  before <- ix[-length(ix)]
  keep <- tr$subj_id[now] == tr$subj_id[before]
  if (reset_by_block) {
    if (is.null(tr$block_id) || anyNA(tr$block_id)) cli::cli_abort("Supply scheduled block IDs.")
    keep <- keep & tr$block_id[now] == tr$block_id[before]
  }
  prev[now[keep]] <- tr$cell_id[before[keep]]
  prev
}

#' Inspect position balance and first-order transitions
#'
#' Does each condition occur equally often after each previous condition?
#' Read the transition table from rows (previous) to columns (current).
#' Check this if you expect an earlier trial to affect the next response.
#'
#' @param schedule A complete [generate_design_schedule()] result or the
#'   schedule stored by `evaluate_design(type = "sequential")`.
#' @param reset_by_block If TRUE, count each block start as having no
#'   predecessor. Match the assumption in [trial_process()].
#' @return Scheduled counts by `position`, `transitions` from previous
#'   rows to current columns, and `starts` without a predecessor. Includes
#'   same-cell repetitions. Counts precede missingness and dropout.
#' @details Equal counts at every position do not ensure equal exposure to
#'   each previous condition. Run limits can favour switches. Between-group
#'   cells may have structural zeros. These counts describe the schedule
#'   and cannot establish that carryover occurs.
#' @examples
#' # Compare two order rules on the same study design.
#' conditions <- list(learning = c("incidental", "instruction"))
#' by_position <- design_crossed(conditions, order_seed = 2026,
#'                               position_balance = TRUE, max_run = 2)
#' by_transition <- design_crossed(conditions, order_seed = 2026,
#'                                 transition_balance = TRUE)
#' check_order(generate_design_schedule(by_position, 48, 24))$transitions
#' check_order(generate_design_schedule(by_transition, 48, 24))$transitions
#' # Compare repeats on the diagonal with switches off the diagonal.
#' # The second rule gives 48 * (24 - 1) / 4 = 276 of each transition.
#' @export
check_order <- function(schedule, reset_by_block = FALSE) {
  if (!is.list(schedule) || !is.data.frame(schedule$trials))
    cli::cli_abort("Supply a complete trial schedule.")
  if (!rlang::is_bool(reset_by_block)) cli::cli_abort("reset_by_block must be TRUE or FALSE.")
  check_schedule_key(schedule)
  tr <- schedule$trials
  labels <- schedule$cells$cell_name
  if (length(labels) != schedule$n_cells || anyDuplicated(labels) ||
      !identical(as.integer(schedule$cells$cell_id), seq_along(labels)))
    cli::cli_abort("Invalid scheduled cell labels.")
  cell <- function(ids) factor(ids, levels = seq_along(labels), labels = labels)
  prev <- previous_cell(tr, reset_by_block)
  current <- cell(tr$cell_id)
  list(position = table(current, position = tr$trial_position),
       transitions = table(previous = cell(prev), current),
       starts = table(current = current[is.na(prev)]))
}

lapse_success <- function(dgp) {
  q <- dgp$trial_process$lapse_prob
  if (!is.null(q)) q else if (dgp$chance > 0) dgp$chance else .5
}

trial_adjustments <- function(dgp, tr) {
  p <- dgp$trial_process
  if (is.null(p)) return(NULL)
  pos <- tr$trial_position
  if (!is.numeric(pos) || any(!is.finite(pos)) || any(pos < 1 | pos != floor(pos)) ||
      anyDuplicated(tr[c("subj_id","trial_position")]) ||
      any(pos > tabulate(tr$subj_id)[tr$subj_id])) cli::cli_abort("Invalid within-participant trial positions.")
  rel <- (pos - 1) / pmax(1, tabulate(tr$subj_id)[tr$subj_id] - 1)
  x <- if (p$position == "absolute") pos - 1 else rel
  shift <- x * (p$linear + p$quadratic * x)
  if (!is.null(p$carryover)) {
    prev <- previous_cell(tr, p$reset_by_block)
    i <- which(!is.na(prev))
    h <- p$carryover
    extra <- if (is.matrix(h)) h[cbind(prev[i], tr$cell_id[i])] else h[prev[i]]
    shift[i] <- shift[i] + extra
  }
  if (any(!is.finite(shift))) cli::cli_abort("Nonfinite trial position effect.")
  list(shift = shift, lapse = p$lapse[1] + diff(p$lapse) * rel, q = lapse_success(dgp))
}

trial_probabilities <- function(eta, chance, adjustment) {
  if (is.null(adjustment)) return(chance + (1 - chance) * stats::plogis(eta))
  a <- adjustment
  (1 - a$lapse) * mafc_plogis(eta + a$shift, chance) + a$lapse * a$q
}

position_weights <- function(cells, positions, n_cells, n_positions) {
  counts <- matrix(tabulate(cells + n_cells * (positions - 1L), n_cells * n_positions), n_cells)
  totals <- rowSums(counts)
  if (any(totals == 0L)) cli::cli_abort("A scheduled cell is missing. Its position distribution is undefined.")
  counts / totals
}

position_distribution <- function(dgp, schedule, adjustments = trial_adjustments(dgp, schedule$trials)) {
  if (is.null(dgp$trial_process)) return(dgp)
  tr <- schedule$trials
  a <- adjustments
  # At one position different predecessors can give different shifts.
  group <- tr$trial_position
  if (!is.null(dgp$trial_process$carryover)) {
    key <- group + as.double(max(group)) * match(a$shift, unique(a$shift))
    group <- match(key, unique(key))
  }
  n <- max(group)
  ix <- match(seq_len(n), group)
  dgp$position_distribution <- list(
    weights = position_weights(tr$cell_id, group, dgp$design$n_cells, n),
    shift = a$shift[ix], lapse = a$lapse[ix], q = a$q)
  if (!is.null(dgp$trial_process$carryover)) dgp$position_distribution$group <- group
  dgp
}

position_means <- function(dgp, mu, estimand) {
  a <- dgp$position_distribution
  if (estimand == "marginal") {
    sd <- sqrt(dgp_cell_re_variance(dgp))
    rule <- gh_quad_1d(max(41L, dgp$n_quad))
  }
  vapply(seq_along(mu), function(i) {
    eta <- mu[i] + a$shift
    p <- if (estimand == "conditional") mafc_plogis(eta, dgp$chance) else
      drop(mafc_plogis(outer(eta, sd[i] * rule$nodes, "+"), dgp$chance) %*% rule$weights)
    sum(a$weights[i,] * ((1 - a$lapse) * p + a$lapse * a$q))
  }, 0.)
}

schedule_target <- function(spec, schedule, adjustments = trial_adjustments(spec$dgp, schedule$trials)) {
  if (is.null(spec$dgp$trial_process)) return(spec)
  spec$dgp <- position_distribution(spec$dgp, schedule, adjustments)
  if (spec$criterion == "rope")
    check_rope_range(spec$rope, spec$dgp, spec$contrast_weights, spec$scale, spec$criterion)
  if (spec$scale != "logit" && any(spec$dgp$position_distribution$lapse > 0)) {
    null <- probability_contrast_null_status(spec$dgp, spec$contrast_weights, spec$scale, spec$prob_estimand)
    if (!null$ok && spec$criterion %in% c("power", "both", "joint"))
      cli::cli_abort(null$reason, class = "glmmplanr_inapplicable_target")
    spec$has_null_target <- null$ok
  }
  spec$true_prob_diff <- true_prob_effect(spec$dgp, spec$contrast_weights, spec$prob_estimand)
  spec$true_prob_diff_pp <- 100 * spec$true_prob_diff
  spec$true_effect_target <- switch(spec$scale, logit = spec$true_beta,
                                    prob = spec$true_prob_diff, pp = spec$true_prob_diff_pp)
  spec
}

transition_description <- function() {
  "Each group has balanced positions and all four first-order transitions across complete sessions. Counts include transitions across breaks."
}

# A sequence and its complement contribute one AB and one BA per switch,
# one AA and one BB per repeat. Over two pairs of length 2m use m-1 and m
# switches. Each ordered pair then occurs exactly 2m-1 times.
transition_order <- function(groups, switches, max_run) {
  m <- length(groups[[1L]])
  labels <- rep(sample.int(2L), length.out = switches + 1L)
  runs <- integer(length(labels))
  for (j in 1:2) {
    n <- sum(labels == j)
    if (is.null(max_run) || max_run >= m) {
      sizes <- diff(c(0L, sort(sample.int(m - 1L, n - 1L)), m))
    } else {
      # Leave between 1 and max_run items for every remaining run.
      left <- m
      sizes <- integer(n)
      for (k in seq_len(n)) {
        lo <- max(1, left - (n - k) * as.double(max_run))
        hi <- min(max_run, left - (n - k))
        sizes[k] <- lo - 1L + sample.int(hi - lo + 1L, 1L)
        left <- left - sizes[k]
      }
      sizes <- sizes[sample.int(n)]
    }
    runs[labels == j] <- sizes
  }
  pattern <- rep(labels, runs)
  perm <- integer(2L * m)
  for (j in 1:2) perm[pattern == j] <- groups[[j]]
  perm
}

order_trials <- function(tr, design) {
  size <- design$testlet_size
  # Within each full list set, cell labels are permutations of the
  # first participant's labels. A shared order preserves any run bound.
  rows_by_person <- split(seq_len(nrow(tr)), tr$subj_id)
  cohort <- if (isTRUE(design$position_balance)) design$n_bs_cells * design$n_ls_lists else 1L
  order_set <- function(first, switches = NULL) {
    rows <- rows_by_person[[first]]
    units <- matrix(rows, nrow = size)
    perm <- sample.int(ncol(units))
    if (!is.null(switches)) {
      groups <- split(perm, tr$cell_id[units[1,perm]])
      perm <- transition_order(groups, switches, design$max_run)
    } else if (!is.null(design$max_run)) {
      groups <- split(perm, tr$cell_id[units[1,perm]])
      left <- lengths(groups)
      previous <- 0L
      run <- 0L
      for (k in seq_along(perm)) {
        eligible <- which(left > 0L)
        if ((run + 1) * size > design$max_run) eligible <- setdiff(eligible, previous)
        if (!length(eligible) || size > design$max_run) cli::cli_abort(
          "max_run is infeasible for this allocation.", class = "glmmplanr_infeasible_run")
        best <- eligible[left[eligible] == max(left[eligible])]
        j <- best[sample.int(length(best), 1L)]
        perm[k] <- groups[[j]][left[j]]
        left[j] <- left[j] - 1L
        run <- if (j == previous) run + 1L else 1L
        previous <- j
      }
    }
    if (cohort == 1L) return(as.vector(units[,perm,drop=FALSE]))
    positions <- as.vector(matrix(seq_along(rows), nrow = size)[,perm,drop=FALSE])
    unlist(lapply(rows_by_person[first + seq_len(cohort) - 1L],
                  function(ids) ids[positions]), use.names = FALSE)
  }
  starts <- seq.int(1L, length(rows_by_person), by = cohort)
  if (isTRUE(design$transition_balance)) {
    m <- length(rows_by_person[[1L]]) %/% 2L
    ix <- lapply(starts[seq.int(1L, length(starts), 2L)], function(first) {
      q <- m - 2L + sample.int(2L, 1L)
      c(order_set(first, q), order_set(first + cohort, 2L * m - 1L - q))
    })
  } else {
    ix <- lapply(starts, order_set)
  }
  out <- tr[unlist(ix, use.names = FALSE), , drop = FALSE]
  rownames(out) <- NULL
  out
}
