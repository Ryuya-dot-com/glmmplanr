# Order matters for the table shown to the researcher. A search that
# assigns random streams sorts its own copy before assigning identifiers.
allocation_pairs <- function(design, allocations, allow_extra = FALSE) {
  cols <- c("n_subj", "n_item")
  if (!is.data.frame(allocations) || !nrow(allocations) ||
      !all(cols %in% names(allocations)) || anyDuplicated(names(allocations)) ||
      (!allow_extra && ncol(allocations) != 2L))
    cli::cli_abort("Supply a nonempty {.arg allocations} data frame with n_subj and n_item.")
  a <- as.data.frame(allocations)[cols]
  for (nm in cols) {
    x <- a[[nm]]
    if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x)) ||
        any(x < 1 | x != floor(x) | x > .Machine$integer.max))
      cli::cli_abort("{.val {nm}} must contain positive integers.")
    a[[nm]] <- as.integer(x)
  }
  if (anyDuplicated(a)) cli::cli_abort("Supply distinct participant and item pairs.")
  if (any(a$n_subj %% design$k_subj != 0 | a$n_item %% design$k_item != 0))
    cli::cli_abort("Each pair must use a multiple of {design$k_subj} participants and a multiple of {design$k_item} items. No rounding is applied.")
  if (isTRUE(design$transition_balance) && any(a$n_item < 4L))
    cli::cli_abort("transition_balance requires at least four items.")
  a
}

#' Check Participant and Item Counts Before Simulation
#'
#' @param object A design from [design_crossed()].
#' @param ... Unused. Name `allocations` explicitly.
#' @param allocations Optional data frame with exactly two columns, `n_subj`
#'   and `n_item`. Each row is one distinct candidate. The bank can be larger
#'   than the number of items seen by each person.
#' @return With no allocations, a row of design constraints. Otherwise, one
#'   row per input pair in the original order. `items_per_subject` counts
#'   distinct assigned items. Multiply by `trials_per_pair` to obtain
#'   `trials_per_subject` before losses. `scheduled` counts all planned trials.
#'   `expected_rounded` applies participant dropout and trial attrition.
#'   Counts alone cannot confirm ordering constraints or item exposure.
#'   Use [generate_design_schedule()] to check the actual assignment,
#'   including any `max_run` constraint, then call `summary(schedule)`.
#' @examples
#' d <- design_crossed(list(method = c("restudy", "retrieval")), items_per_subject = 8)
#' pairs <- data.frame(n_subj = c(48, 72), n_item = c(16, 24))
#' summary(d, allocations = pairs)
#' summary(generate_design_schedule(d, 48, 16))
#' @export
summary.glmmplanr_design <- function(object, ..., allocations = NULL) {
  if (...length()) cli::cli_abort("Name {.arg allocations} and remove unused arguments.")
  if (is.null(allocations)) {
    return(data.frame(allocation = object$allocation, participant_multiple = object$k_subj,
      item_multiple = object$k_item,
      items_per_subject = if (is.null(object$items_per_subject)) NA_integer_ else object$items_per_subject,
      trials_per_pair = object$trials_per_pair,
      attrition = object$attrition, participant_dropout = dropout_rate(object)))
  }
  a <- allocation_pairs(object, allocations)
  a$scheduled <- compute_scheduled_trials(object, a$n_subj, a$n_item)
  a$expected_rounded <- compute_expected_trials(object, a$n_subj, a$n_item)
  a$items_per_subject <- if (is.null(object$items_per_subject)) a$n_item else object$items_per_subject
  a$trials_per_pair <- object$trials_per_pair
  a$trials_per_subject <- a$scheduled %/% a$n_subj
  if (!is.null(object$max_run)) a$order_check <- "pending: generate_design_schedule()"
  a[c("n_subj", "n_item", "items_per_subject", "trials_per_pair", "trials_per_subject",
      "scheduled", "expected_rounded", intersect("order_check", names(a)))]
}

# Candidate order fixes the mapping from allocations to simulation streams.
search_allocations <- function(spec, scenarios, allocations, n_subj_range, n_item_range, prefer) {
  exact <- !is.null(allocations)
  des <- spec$dgp$design
  designs <- list(des)
  if (!is.null(scenarios)) {
    if (!is.list(scenarios) || length(scenarios) < 2L ||
        !all(vapply(scenarios, inherits, logical(1L), "glmmplanr_dgp"))) {
      cli::cli_abort("{.arg scenarios} must contain at least two calibrated DGPs.")
    }
    for (scenario in scenarios) {
      d <- scenario$design
      if (!setequal(names(spec$contrast_weights), d$cells$cell_name)) {
        cli::cli_abort("All scenarios must define the same cells for the requested contrast.")
      }
      if (spec$scale == "logit" && !identical(des$X_cells, d$X_cells)) {
        cli::cli_abort("A logit-scale comparison requires the same coefficient coding in all scenarios.")
      }
    }
    designs <- lapply(scenarios, `[[`, "design")
  }

  if (exact) {
    for (d in designs) {
      grid_df <- allocation_pairs(d, allocations)
      compute_scheduled_trials(d, grid_df$n_subj, grid_df$n_item)
    }
    grid_df <- grid_df[order(grid_df$n_item, grid_df$n_subj), , drop = FALSE]
    rownames(grid_df) <- NULL
    s_grid <- sort(unique(grid_df$n_subj))
    i_grid <- unique(grid_df$n_item)
  } else {
    s_grid <- valid_multiples(n_subj_range, common_balance(designs, "k_subj"), "n_subj_range")
    i_grid <- valid_multiples(n_item_range, common_balance(designs, "k_item"), "n_item_range")
    for (arg in c("n_subj_range", "n_item_range")) {
      requested <- if (arg == "n_subj_range") n_subj_range else n_item_range
      grid <- if (arg == "n_subj_range") s_grid else i_grid
      if (length(requested) != 2L && any(!requested %in% grid)) {
        cli::cli_warn("List balance adjusted {.arg {arg}} from {.val {requested}} to {.val {grid}}. Check the available sample size.")
      }
    }
    if (any(vapply(designs, function(d) isTRUE(d$transition_balance), logical(1L)))) {
      i_grid <- i_grid[i_grid >= 4L]
      if (!length(i_grid)) cli::cli_abort("transition_balance requires at least four items.")
    }
    min_items <- max(1L, unlist(lapply(designs, `[[`, "items_per_subject")))
    i_grid <- i_grid[i_grid >= min_items]
    if (!length(i_grid)) cli::cli_abort("No candidate item bank can supply {.arg items_per_subject}.")

    grid_df <- expand.grid(n_subj = s_grid, n_item = i_grid, KEEP.OUT.ATTRS = FALSE)
  }
  constrained <- Filter(function(d) !is.null(d$max_run), designs)
  excluded <- NULL
  if (length(constrained)) {
    # Partial item samples can change feasibility even at the same bank size.
    feasible_run <- function(ns, ni) all(vapply(constrained, function(d) {
      tryCatch({
        generate_design_schedule(d, ns, ni)
        TRUE
      }, glmmplanr_infeasible_run = function(e) FALSE)
    }, logical(1)))
    keep <- mapply(feasible_run, grid_df$n_subj, grid_df$n_item)
    if (exact && !all(keep)) cli::cli_abort("An exact allocation violates max_run.")
    if (!any(keep)) cli::cli_abort("No candidate satisfies max_run in all required schedules.")
    excluded <- grid_df[!keep, , drop = FALSE]
    grid_df <- grid_df[keep, , drop = FALSE]
    rownames(grid_df) <- NULL
    s_grid <- unique(grid_df$n_subj)
    i_grid <- unique(grid_df$n_item)
  }
  # Filter before assigning stream slots, fitting a surface or counting tests.
  # Every required scenario must admit the same allocation.
  targets <- if (is.null(scenarios)) list(planned = spec$dgp) else scenarios
  if (is.null(names(targets)) || any(!nzchar(names(targets))))
    names(targets) <- paste0("scenario_", seq_along(targets))
  excluded_target <- NULL
  if (spec$scale != "logit" && spec$criterion != "ci_width") {
    for (name in names(targets)) {
      dgp <- targets[[name]]
      if (is.null(dgp$trial_process)) next
      sp <- spec
      sp$dgp <- dgp
      sp$contrast_weights <- align_cell_weights(dgp$design, spec$contrast_weights)
      reason <- mapply(function(ns, ni) {
        schedule <- generate_design_schedule(dgp$design, ns, ni)
        if (!schedule$identifiable) return("The scheduled cells are not identifiable.")
        tryCatch({
          scheduled <- schedule_target(sp, schedule)
          if (sp$criterion != "rope" && zero_target(scheduled))
            "The scheduled effect is zero. Detection measures Type I error." else ""
        }, glmmplanr_inapplicable_target = conditionMessage)
      }, grid_df$n_subj, grid_df$n_item)
      omit <- nzchar(reason)
      if (!any(omit)) next
      excluded_target <- rbind(excluded_target, data.frame(grid_df[omit, , drop = FALSE],
        scenario = name, reason = reason[omit]))
      if (all(omit))
        cli::cli_abort("No allocation is applicable in every scenario. Scenario {.val {name}}. {reason[1L]}",
                       class = "glmmplanr_inapplicable_target", excluded = excluded_target)
      grid_df <- grid_df[!omit, , drop = FALSE]
      rownames(grid_df) <- NULL
      s_grid <- unique(grid_df$n_subj)
      i_grid <- unique(grid_df$n_item)
    }
  }
  n_grid_stride <- nrow(grid_df)
  grid_df$orig_grid_id <- seq_len(n_grid_stride)
  grid_df$grid_id <- seq_len(n_grid_stride)
  scheduled <- lapply(designs, compute_scheduled_trials, grid_df$n_subj, grid_df$n_item)
  grid_df$n_trials_scheduled <- Reduce(pmax, scheduled)
  grid_df$n_trials_expected <- Reduce(pmax, lapply(designs, compute_expected_trials, grid_df$n_subj, grid_df$n_item))
  if (!is.null(scenarios)) {
    grid_df$n_trials_scheduled_max <- grid_df$n_trials_scheduled
    grid_df$n_trials_scheduled_mean <- Reduce(`+`, lapply(scheduled, as.numeric)) / length(designs)
  }
  grid_df$preference_score <- compute_preference_score(grid_df, prefer = prefer)
  list(grid = grid_df, participants = s_grid, items = i_grid, excluded = excluded,
       excluded_target = excluded_target)
}
