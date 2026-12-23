#' Check Item Exposure in an Existing Trial Schedule
#'
#' @param object,x An unchanged result from [generate_design_schedule()].
#' @param ... Reserved for future use.
#' @return `summary()` returns a one-row data frame before dropout or trial loss.
#'   The minimum and maximum count distinct participants per item, including
#'   unused items. `item_sets` counts distinct sets of item IDs across participants,
#'   ignoring presentation order, conditions and repetitions. Participants who
#'   see the same items in different conditions share one item set.
#'   `identifiable` checks cell presence and fixed-effect rank only. `print()`
#'   displays these counts and returns the original schedule invisibly.
#' @examples
#' d <- design_crossed(list(), items_per_subject = 6)
#' schedule <- generate_design_schedule(d, 20, 12)
#' summary(schedule)
#' @export
summary.glmmplanr_schedule <- function(object, ...) {
  if (...length()) cli::cli_abort("Remove unused schedule arguments.")
  check_schedule_key(object)
  tr <- object$trials
  n <- object$n_subj
  k <- object$n_item
  m <- if (is.null(object$items_per_subject)) k else object$items_per_subject
  r <- object$trials_per_pair
  if (!isTRUE(n == nlevels(tr$subj) && k == nlevels(tr$item) &&
              nrow(tr) == as.double(n) * m * r))
    cli::cli_abort("Schedule counts changed. Regenerate the schedule.")
  # Each assigned pair has exactly r rows. Avoid a dense person-by-bank table.
  exposure <- tabulate(tr$item_id, k) %/% r
  sets <- 1L
  if (m < k) {
    first <- order(tr$subj_id, tr$item_id, method = "radix")[seq.int(1L, nrow(tr), by = r)]
    sets <- length(unique(split(tr$item_id[first], tr$subj_id[first])))
  }
  data.frame(n_subj = n, n_item = k, items_per_subject = m, trials_per_pair = r,
             trials_per_subject = m * r, scheduled = nrow(tr),
             min_people_per_item = min(exposure), max_people_per_item = max(exposure),
             item_sets = sets, identifiable = object$identifiable)
}

#' @rdname summary.glmmplanr_schedule
#' @export
print.glmmplanr_schedule <- function(x, ...) {
  s <- summary(x, ...)
  cat(sprintf("%d participants, %d items, %d scheduled trials before losses\n",
              s$n_subj, s$n_item, s$scheduled))
  cat(sprintf("Per participant: %d distinct items | Presentations per item: %d | Trials: %d\n",
              s$items_per_subject, s$trials_per_pair, s$trials_per_subject))
  cat(sprintf("Participants per item: %d to %d | Distinct item sets: %d\n",
              s$min_people_per_item, s$max_people_per_item, s$item_sets))
  if (!s$identifiable) cat("Check allocation:", x$identifiability_reason, "\n")
  invisible(x)
}
