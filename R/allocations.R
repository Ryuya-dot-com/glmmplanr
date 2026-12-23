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
