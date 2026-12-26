#' Decide Which Conditions Each Participant and Item Will Encounter
#'
#' @description
#' Will each learner answer each word once? Use `allocation = "latin_square"`
#' to rotate conditions across lists. If each learner belongs to just one
#' group, consider `"between_subj"`. Use `summary(des, allocations = ...)`
#' to check the number of trials per learner before simulating.
#'
#' Run `example("design_crossed")` to compare workloads.
#'
#' @param factors Named list mapping factor names to character vectors of at
#'   least 2 level names (ordered from reference/control to focal/treatment).
#'   Factor names must yield distinct coefficient names after R appends the
#'   contrast numbers. For example, the eleventh contrast of `task` and the
#'   first contrast of `task1` would both be called `task11`.
#'   Use `list()` for a single cell named `overall` with intercepts only.
#' @param allocation Character string specifying the experimental allocation
#'   preset:
#'   * `"latin_square"` (default): Counterbalanced Latin square across crossed
#'     within-subject and within-item factors so each subject sees each item at
#'     most once and list multiplicity is enforced automatically. For mixed
#'     designs (some factors between-subject or between-item and others rotated
#'     across lists), keep `allocation = "latin_square"` and name the
#'     between-unit factors in `between_subj` and/or `between_item`.
#'   * `"between_subj"`: Preset treating all factors (unless overridden by
#'     `between_item`) as between-subject groups completing a common item bank.
#'   * `"between_item"`: Preset partitioning items across all factors (unless
#'     overridden by `between_subj`) while subjects see all items.
#'   * `"crossed"`: Full factorial within-subject and within-item **repetition**
#'     (every subject sees the same item repeatedly under every within-pair
#'     condition; use `"latin_square"` instead when each subject sees each item
#'     only once).
#'   * `"testlet"`: Same as `"latin_square"` with passages/testlets grouping
#'     multiple items (default `testlet_size = 4`).
#' @param between_subj Optional vector of distinct factor names varied between
#'   participants (e.g., `"group"` for L1 vs L2 learners). Classroom-level
#'   assignment would require an additional clustering level.
#' @param between_item Optional vector of distinct factor names varied between
#'   items (e.g., `"word_freq"` for low- vs high-frequency target words).
#' @param testlet_size Optional integer \eqn{\ge 2} specifying the number of
#'   questions nested within each reading/listening passage (testlet).
#'   Supplying this value enables nesting with any allocation.
#' @param contrast Contrast coding scheme automatically attached to all design
#'   factors: `"sum"` (default, centered indicators with `(-0.5, +0.5)` for two
#'   levels),
#'   `"helmert"` (unit-scaled orthogonal Helmert coding), or `"treatment"`.
#' @param attrition Numeric scalar in `[0, 0.9)` giving the independent
#'   trial missingness rate among retained participants (default `0`).
#' @param participant_dropout Probability in `[0, 1)` that a recruited participant
#'   provides no trials, independently of outcomes and trial missingness.
#'
#' @param items_per_subject Number of distinct items drawn without replacement for
#'   each participant from the bank of `n_item` items. NULL uses the entire bank.
#'   Draws are independent across participants, so item and condition exposure
#'   can vary. Nested designs draw complete testlets. Crossed designs present
#'   all within-pair conditions for every selected item.
#' @param position_balance If TRUE, assign a common random order to each
#'   consecutive complete set of Latin-square lists, including all participant
#'   groups. Each position then receives every cell equally often. Each set
#'   gets a fresh draw. Requires an order seed, full presentation, one
#'   condition per participant-item pair and no between-item factors.
#'   This balances the scheduled conditions. Item positions and observed
#'   counts after missingness can still vary. Inspect first-order
#'   transitions separately with [check_order()].
#' @param transition_balance If TRUE, also balance the four ordered pairs
#'   (including repetitions) over each four participants per between-subject
#'   group. Requires two complementary Latin-square lists, complete presentation,
#'   an order seed and an even number of items (at least four). Implies
#'   `position_balance` and excludes testlets. A run limit of two requires
#'   multiples of four items and can make orders predictable. A limit of
#'   one is incompatible with transition balance.
#'   Counts include block boundaries. Check exposure again if a break resets
#'   carryover. Balance alone cannot remove a history effect specific to one pair.
#' @param order_seed Optional seed to randomize presentation independently within
#'   each participant by default. Items in a passage stay together in their original
#'   order. `NULL` preserves the allocation row order. Use different seeds to
#'   check sensitivity to the particular schedule.
#' @param block_size Optional number of trials per block (a multiple of passage
#'   size). The last block may be shorter. Blocks mark breaks without resetting
#'   the position effect.
#' @param max_run Optional maximum consecutive trials from the same design cell
#'   across the session. Requires an order seed. Without transition balance,
#'   uses randomized tie breaking
#'   among the most frequent eligible cells. This can favour switches
#'   even when the limit permits repetitions.
#' @param item_seed Integer seed for the item allocation (default 1). A design
#'   point uses the same schedule across response replications and engines, so
#'   [optimize_sample_size()], [evaluate_design_point()], and
#'   [validate_design_point()] evaluate operating characteristics conditional on
#'   this fixed item-presentation layout. Vary `item_seed` across `scenarios`
#'   to assess sensitivity to different draws from the item bank.
#'
#' @return An S3 object of class `"glmmplanr_design"` containing cell tables,
#'   contrast matrices, design matrices (`X_cells`, `Z_subj_cells`,
#'   `Z_item_cells`), and list-balance multiplicity constants (`k_subj`,
#'   `k_item`).
#'
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' allocations <- data.frame(n_subj = c(48, 72), n_item = c(24, 16))
#' burden <- summary(des, allocations = allocations)
#' burden[c("n_subj", "n_item", "trials_per_subject", "scheduled")]
#' # Both plans schedule 1,152 responses. The first needs fewer learners.
#' # The second requires fewer answers from each learner.
#' des$cells$cell_name
#' # Pass these condition names to calibrate_dgp().
#' @export
design_crossed <- function(
  factors,
  allocation = c("latin_square", "between_subj", "between_item", "crossed", "testlet"),
  between_subj = NULL,
  between_item = NULL,
  testlet_size = NULL,
  contrast = c("sum", "helmert", "treatment"),
  attrition = 0,
  participant_dropout = 0,
  items_per_subject = NULL,
  item_seed = 1L,
  order_seed = NULL,
  block_size = NULL,
  max_run = NULL,
  position_balance = FALSE,
  transition_balance = FALSE
) {
  order_seed <- validate_integer_seed(order_seed, "order_seed", allow_null = TRUE)
  if (!is.null(block_size)) block_size <- validate_positive_int(block_size, "block_size")
  if (!is.null(max_run)) {
    max_run <- validate_positive_int(max_run, "max_run")
    if (is.null(order_seed)) cli::cli_abort("Set order_seed when limiting runs.")
  }
  allocation <- match.arg(allocation)
  contrast <- match.arg(contrast)

  if (!is.list(factors) ||
      (length(factors) && (is.null(names(factors)) || anyNA(names(factors)) ||
                          any(!nzchar(names(factors)))))) {
    cli::cli_abort(c(
      "{.arg factors} must be a named list of factor levels, or an empty list for an intercept-only design.",
      "i" = 'Example: {.code design_crossed(list(condition = c("control", "treatment")))}'
    ))
  }
  factor_names <- as.character(names(factors))
  if (anyDuplicated(factor_names) || anyDuplicated(trimws(factor_names))) {
    cli::cli_abort("Factor names in {.arg factors} must be unique.")
  }
  validate_factor_names_vec(factor_names)
  for (fn in factor_names) {
    lv <- as.character(factors[[fn]])
    if (length(lv) < 2L || anyNA(lv) || any(!nzchar(lv)) || anyDuplicated(lv)) {
      cli::cli_abort("Factor {.field {fn}} must have at least 2 unique non-empty level names.")
    }
    factors[[fn]] <- lv
  }

  if (!is.numeric(attrition) || length(attrition) != 1L || is.na(attrition) ||
      attrition < 0 || attrition >= 0.9) {
    cli::cli_abort("{.arg attrition} must be a numeric scalar in [0, 0.9).")
  }

  if (length(participant_dropout) != 1L || !is.numeric(participant_dropout) ||
      !is.finite(participant_dropout) || participant_dropout < 0 || participant_dropout >= 1) {
    cli::cli_abort("{.arg participant_dropout} must be a probability in [0, 1).")
  }

  # Preset handling for allocation
  if (allocation == "between_subj" && is.null(between_subj)) {
    between_subj <- setdiff(factor_names, as.character(between_item))
  }
  if (allocation == "between_item" && is.null(between_item)) {
    between_item <- setdiff(factor_names, as.character(between_subj))
  }
  if (allocation == "testlet" && is.null(testlet_size)) {
    testlet_size <- 4L
  }

  between_subj <- if (is.null(between_subj)) character(0) else as.character(between_subj)
  between_item <- if (is.null(between_item)) character(0) else as.character(between_item)

  if (anyDuplicated(between_subj) || anyDuplicated(between_item)) {
    cli::cli_abort("List each factor only once in {.arg between_subj} or {.arg between_item}.")
  }
  overlap <- intersect(between_subj, between_item)
  if (length(overlap)) {
    cli::cli_abort("A factor cannot be both between-subject and between-item: {.val {overlap}}.")
  }
  unknown_bs <- setdiff(between_subj, factor_names)
  unknown_bi <- setdiff(between_item, factor_names)
  if (length(unknown_bs) > 0L) {
    cli::cli_abort("Unknown factor(s) in {.arg between_subj}: {.val {unknown_bs}}.")
  }
  if (length(unknown_bi) > 0L) {
    cli::cli_abort("Unknown factor(s) in {.arg between_item}: {.val {unknown_bi}}.")
  }

  has_testlet <- !is.null(testlet_size)
  if (has_testlet) {
    if (!is.numeric(testlet_size) || !is.null(dim(testlet_size)) ||
        length(testlet_size) != 1L || !is.finite(testlet_size) ||
        testlet_size != floor(testlet_size) || testlet_size < 2 ||
        testlet_size > .Machine$integer.max) {
      cli::cli_abort("{.arg testlet_size} must be a whole integer >= 2 when specified.")
    }
    testlet_size <- as.integer(testlet_size)
  } else {
    testlet_size <- 1L
  }

  if (!is.null(block_size) && block_size %% testlet_size != 0L)
    cli::cli_abort("block_size must preserve whole testlets.")
  if (!is.null(items_per_subject)) {
    if (length(items_per_subject) != 1L || !is.numeric(items_per_subject) ||
        !is.null(dim(items_per_subject)) || !is.finite(items_per_subject) ||
        items_per_subject != floor(items_per_subject) || items_per_subject < 1 ||
        items_per_subject > .Machine$integer.max || items_per_subject %% testlet_size != 0) {
      cli::cli_abort("{.arg items_per_subject} must be a positive integer multiple of the testlet size ({testlet_size}).")
    }
    if (length(item_seed) != 1L || !is.numeric(item_seed) || !is.finite(item_seed) ||
        abs(item_seed) > .Machine$integer.max || item_seed != trunc(item_seed)) {
      cli::cli_abort("{.arg item_seed} must be a single finite integer seed.")
    }
    items_per_subject <- as.integer(items_per_subject)
  }

  within_subj <- setdiff(factor_names, between_subj)
  within_item <- setdiff(factor_names, between_item)
  ls_factors <- intersect(within_subj, within_item)

  # Build canonical cell grid in outer-to-inner factor order so
  # cell 1..M follows natural reading order (e.g., incidental_massed,
  # incidental_distributed, intentional_massed, intentional_distributed).
  cells <- subfactor_grid(factors, factor_names)

  contr_list <- list()
  for (fn in factor_names) {
    lv <- factors[[fn]]
    f_col <- factor(cells[[fn]], levels = lv)
    cm <- build_contrast_matrix(lv, scheme = contrast)
    stats::contrasts(f_col) <- cm
    cells[[fn]] <- f_col
    contr_list[[fn]] <- cm
  }

  cells$cell_name <- if (length(factor_names)) {
    do.call(paste, c(unname(as.list(cells)), sep = "_"))
  } else {
    "overall"
  }
  cells$cell_id <- seq_len(nrow(cells))
  rownames(cells) <- cells$cell_name

  # Build fixed and random design matrices on the unique cells
  fixed_rhs <- if (length(factor_names)) {
    stats::reformulate(paste(factor_names, collapse = " * "))
  } else {
    ~ 1
  }
  X_cells <- stats::model.matrix(fixed_rhs, data = cells)
  effect_map <- build_effect_map(fixed_rhs, cells, X_cells)

  subj_rhs <- if (length(within_subj) > 0L) {
    stats::reformulate(paste(within_subj, collapse = " * "))
  } else {
    ~ 1
  }
  item_rhs <- if (length(within_item) > 0L) {
    stats::reformulate(paste(within_item, collapse = " * "))
  } else {
    ~ 1
  }
  Z_subj_cells <- stats::model.matrix(subj_rhs, data = cells)
  Z_item_cells <- stats::model.matrix(item_rhs, data = cells)

  if (has_testlet) {
    Z_testlet_cells <- Z_item_cells
    testlet_rhs <- item_rhs
  } else {
    Z_testlet_cells <- NULL
    testlet_rhs <- NULL
  }

  # Compute list-balance multiplicity constants
  n_bs_cells <- if (length(between_subj) > 0L) {
    prod(vapply(factors[between_subj], length, integer(1L)))
  } else {
    1L
  }
  n_bi_cells <- if (length(between_item) > 0L) {
    prod(vapply(factors[between_item], length, integer(1L)))
  } else {
    1L
  }
  n_ls_lists <- if (allocation != "crossed" && length(ls_factors) > 0L) {
    prod(vapply(factors[ls_factors], length, integer(1L)))
  } else {
    1L
  }
  trials_per_pair <- if (allocation == "crossed" && length(ls_factors) > 0L) {
    as.integer(prod(vapply(factors[ls_factors], length, integer(1L))))
  } else {
    1L
  }

  if (!rlang::is_bool(position_balance)) cli::cli_abort("position_balance must be TRUE or FALSE.")
  if (!rlang::is_bool(transition_balance)) cli::cli_abort("transition_balance must be TRUE or FALSE.")
  if (transition_balance) {
    if (n_ls_lists != 2L || testlet_size != 1L)
      cli::cli_abort("transition_balance requires two complementary Latin-square lists without testlets.")
    if (identical(max_run, 1L))
      cli::cli_abort("transition_balance requires repetitions. Use max_run of at least two.")
    position_balance <- TRUE
  }
  if (position_balance) {
    if (is.null(order_seed)) cli::cli_abort("Set order_seed for position_balance.")
    if (!is.null(items_per_subject) || n_bi_cells > 1L || trials_per_pair > 1L)
      cli::cli_abort("position_balance requires full lists, no between-item factors and one presentation per participant-item pair.")
  }

  k_subj <- as.integer(n_bs_cells * n_ls_lists)
  k_item <- as.integer(n_bi_cells * n_ls_lists * testlet_size)
  if (transition_balance) {
    k_subj <- 2L * k_subj
    # With an odd number m per cell and runs <= 2, both lists would
    # need at least m switches, exceeding the joint budget of 2m - 1.
    if (identical(max_run, 2L)) k_item <- 4L
  }

  structure(
    list(
      factors = factors,
      factor_names = factor_names,
      allocation = allocation,
      between_subj = between_subj,
      between_item = between_item,
      within_subj = within_subj,
      within_item = within_item,
      ls_factors = ls_factors,
      has_testlet = has_testlet,
      testlet_size = testlet_size,
      contrast = contrast,
      contrasts = contr_list,
      attrition = attrition,
      participant_dropout = participant_dropout,
      items_per_subject = items_per_subject,
      order_seed = order_seed, block_size = block_size, max_run = max_run,
      position_balance = position_balance,
      transition_balance = transition_balance,
      item_seed = if (!is.null(items_per_subject)) as.integer(item_seed),
      cells = cells,
      n_cells = nrow(cells),
      fixed_rhs = fixed_rhs,
      subj_rhs = subj_rhs,
      item_rhs = item_rhs,
      testlet_rhs = testlet_rhs,
      X_cells = X_cells,
      Z_subj_cells = Z_subj_cells,
      Z_item_cells = Z_item_cells,
      Z_testlet_cells = Z_testlet_cells,
      effect_map = effect_map,
      n_ls_lists = as.integer(n_ls_lists),
      n_bs_cells = as.integer(n_bs_cells),
      n_bi_cells = as.integer(n_bi_cells),
      trials_per_pair = trials_per_pair,
      k_subj = k_subj,
      k_item = k_item
    ),
    class = "glmmplanr_design"
  )
}

design_testlet <- function(
  factors,
  testlet_size = 4L,
  between_subj = NULL,
  between_item = NULL,
  contrast = c("sum", "helmert", "treatment"),
  attrition = 0,
  participant_dropout = 0,
  items_per_subject = NULL,
  item_seed = 1L,
  order_seed = NULL,
  block_size = NULL,
  max_run = NULL,
  position_balance = FALSE
) {
  design_crossed(
    factors = factors,
    allocation = "testlet",
    between_subj = between_subj,
    between_item = between_item,
    testlet_size = testlet_size,
    contrast = contrast,
    attrition = attrition,
    participant_dropout = participant_dropout,
    items_per_subject = items_per_subject,
    item_seed = item_seed, order_seed = order_seed, block_size = block_size, max_run = max_run,
    position_balance = position_balance
  )
}

#' Validate Factor Names Against Reserved Schedule and Formula Identifiers
#' @noRd
reserved_design_columns <- c(
  "subj", "item", "testlet",
  "subj_id", "item_id", "testlet_id",
  "list_id", "cell_id", "cell_name", "trial_id", "trial_position", "block_id", "first_look", "schedule_id", "y",
  "Z_subj_cells", "Z_item_cells", "Z_testlet_cells"
)

validate_factor_names_vec <- function(factor_names) {
  if (!length(factor_names)) return(invisible(TRUE))
  fn_trim <- trimws(as.character(factor_names))
  bad <- unique(factor_names[factor_names %in% reserved_design_columns | fn_trim %in% reserved_design_columns])
  if (length(bad) > 0L) {
    cli::cli_abort(c(
      "Factor names cannot use reserved column names ({.val {bad}}).",
      "i" = "Reserved names: {.val {reserved_design_columns}}.",
      "i" = "Choose a descriptive condition name (e.g., {.val condition}, {.val task}, {.val group})."
    ))
  }
  invisible(TRUE)
}

#' Build a Factor Contrast Matrix
#' @noRd
build_contrast_matrix <- function(levels_chr, scheme = c("sum", "helmert", "treatment")) {
  scheme <- match.arg(scheme)
  L <- length(levels_chr)
  if (scheme == "sum") {
    # Centered deviation coding: columns sum to 0, each column j compares
    # level (j + 1) vs level 1 with unit step (-0.5, +0.5 for L = 2).
    cm <- matrix(-1 / L, nrow = L, ncol = L - 1L)
    for (j in seq_len(L - 1L)) {
      cm[j + 1L, j] <- (L - 1L) / L
    }
    colnames(cm) <- as.character(seq_len(L - 1L))
  } else if (scheme == "helmert") {
    # Unit-scaled orthogonal Helmert coding (Schad et al., 2020)
    cm <- stats::contr.helmert(L)
    for (j in seq_len(L - 1L)) {
      cm[, j] <- cm[, j] / (j + 1L)
    }
    colnames(cm) <- as.character(seq_len(L - 1L))
  } else {
    cm <- stats::contr.treatment(L)
  }
  rownames(cm) <- levels_chr
  cm
}

# Character indexing silently selects the first match, even for an explicit term.
checked_coefficient_names <- function(X) {
  cols <- colnames(X)
  i <- anyDuplicated(cols)
  if (i) {
    cli::cli_abort(c(
      "Duplicate coefficient name {.val {cols[i]}} in the design matrix.",
      "i" = "Rename a factor and rebuild the design so each contrast has a unique name."
    ))
  }
  cols
}

#' Map Term Labels (e.g. "exposure:spacing") to Model Matrix Columns
#' @noRd
build_effect_map <- function(fixed_rhs, cells, X_cells) {
  assign_idx <- attr(X_cells, "assign")
  term_labels <- attr(stats::terms(fixed_rhs), "term.labels")
  col_names <- checked_coefficient_names(X_cells)
  map <- list("(Intercept)" = col_names[assign_idx == 0L])
  for (i in seq_along(term_labels)) {
    map[[term_labels[i]]] <- col_names[assign_idx == i]
  }
  map
}

#' Find Sample Sizes That Balance the Lists
#'
#' For a range of two values, return all positive multiples of `k` inside
#' the range. For one value or three or more values, round each to the
#' nearest multiple of `k`, with a minimum of `k`, and remove duplicates.
#' Ties use R's `round()` on the quotient, so the count can decrease.
#' Check workload and other design constraints separately.
#'
#' @param n_range Integer scalar or length-2 range `c(min, max)` or explicit vector.
#' @param k Positive integer multiplicity required for exact list balance.
#' @param arg_name Name for error reporting.
#' @return Sorted integer vector of multiples of `k`. A range containing
#'   no positive multiple raises an error.
#' @examples
#' # Four lists require groups of four learners.
#' valid_multiples(c(10, 20), k = 4)  # 12, 16 and 20 are feasible in this range.
#' # Two numbers define a range. To check just two fixed counts, use remainders.
#' c(10, 20) %% 4 == 0
#' @export
valid_multiples <- function(n_range, k, arg_name = "n_range") {
  k <- validate_positive_int(k, "k", 1L)
  if (!is.numeric(n_range) || !is.null(dim(n_range)) || length(n_range) < 1L ||
      any(!is.finite(n_range)) || any(n_range < 1) ||
      any(n_range != floor(n_range)) || any(n_range > .Machine$integer.max)) {
    cli::cli_abort("{.arg {arg_name}} must contain positive whole integers.")
  }
  if (length(n_range) == 1L) {
    val <- as.integer(round(n_range / k) * k)
    if (val < k) val <- k
    return(val)
  }
  if (length(n_range) == 2L) {
    if (n_range[1L] > n_range[2L]) {
      cli::cli_abort("{.arg {arg_name}} range c(min, max) must satisfy min <= max.")
    }
    lo <- as.integer(ceiling(n_range[1L] / k) * k)
    hi <- as.integer(floor(n_range[2L] / k) * k)
    if (lo < k) lo <- k
    if (hi < lo) {
      cli::cli_abort(
        "No multiple of list balance factor {.val {k}} exists inside {.arg {arg_name}} = c({n_range[1L]}, {n_range[2L]})."
      )
    }
    return(seq.int(lo, hi, by = k))
  }
  vals <- round(n_range / k) * k
  vals <- sort(unique(as.integer(pmax(vals, k))))
  vals
}

#' Generate a Trial Schedule for Participants and Items
#'
#' Use `summary()` on the design to compare workloads. Once you have
#' chosen the counts, generate one row for each scheduled response.
#' Check the order with [check_order()] before exporting the trials.
#'
#' @details
#' The schedule precedes participant dropout and trial loss. The counts
#' respect the design's list multiples. When each participant sees only
#' part of the bank, random sampling can leave some items unused or
#' entire cells unrepresented. Check `summary(schedule)` before use.
#' @param design A `"glmmplanr_design"` object.
#' @param n_subj Recruited participant count, at least `design$k_subj`.
#' @param n_item Bank size, at least `design$k_item`. Transition balance
#'   requires at least four items.
#' @param strict If `TRUE` (default), require exact multiples of `k_subj`
#'   and `k_item`. If `FALSE`, round each count to the nearest multiple
#'   after the minimum checks. Check the resulting counts in the schedule.
#' @param diagnostics If TRUE, include `item_exposure` with one row per planned
#'   item. `n_scheduled` counts trials before missingness or dropout. Items share
#'   a `component` if a chain of participants was scheduled to see them in common.
#'   Unscheduled items each form an isolated component. The `cell_exposure`
#'   table counts scheduled trials in each design cell.
#' @return A `glmmplanr_schedule` list containing the trial data frame `trials` (with
#'   `subj_id`, `item_id`, optional `testlet_id`, `list_id`, `cell_id`,
#'   `trial_id`, within-person `trial_position`, `block_id`, `schedule_id` and factor
#'   columns). Use `trials$cell_id` to select rows of `design$X_cells`. Use
#'   [the schedule summary][summary.glmmplanr_schedule] to check the assigned items
#'   and repetitions.
#' @examples
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' schedule <- generate_design_schedule(des, n_subj = 48, n_item = 24)
#' summary(schedule)
#' head(schedule$trials)
#' # Expect one row per learner and word, even if some responses will be missing.
#' nrow(schedule$trials) == 48 * 24
#' @export
generate_design_schedule <- function(design, n_subj, n_item, strict = TRUE, diagnostics = FALSE) {
  if (!rlang::is_bool(strict)) cli::cli_abort("{.arg strict} must be TRUE or FALSE.")
  if (!rlang::is_bool(diagnostics)) cli::cli_abort("{.arg diagnostics} must be TRUE or FALSE.")
  if (!inherits(design, "glmmplanr_design")) {
    cli::cli_abort("{.arg design} must be a {.cls glmmplanr_design} object.")
  }
  if (!is.numeric(n_subj) || !is.null(dim(n_subj)) || length(n_subj) != 1L || !is.finite(n_subj) ||
      !is.numeric(n_item) || !is.null(dim(n_item)) || length(n_item) != 1L || !is.finite(n_item) ||
      n_subj > .Machine$integer.max || n_item > .Machine$integer.max) {
    cli::cli_abort("{.arg n_subj} and {.arg n_item} must be single finite numbers.")
  }
  if (strict && (n_subj != floor(n_subj) || n_item != floor(n_item))) {
    cli::cli_abort("{.arg n_subj} and {.arg n_item} must be whole integers when {.code strict = TRUE}.")
  }
  if (isTRUE(design$transition_balance) && n_item < 4L)
    cli::cli_abort("transition_balance requires at least four items to include repetitions.")
  if (n_subj < design$k_subj || n_item < design$k_item) {
    cli::cli_abort(
      "Sample sizes ({n_subj}, {n_item}) must be at least ({design$k_subj}, {design$k_item})."
    )
  }
  if (strict) {
    n_subj <- as.integer(n_subj)
    n_item <- as.integer(n_item)
    if (n_subj %% design$k_subj != 0L) {
      lo_s <- max(design$k_subj, as.integer(floor(n_subj / design$k_subj)) * design$k_subj)
      hi_s <- as.integer(ceiling(n_subj / design$k_subj)) * design$k_subj
      cli::cli_abort(c(
        "{.arg n_subj} ({n_subj}) must be a multiple of {.val {design$k_subj}} for balanced allocation.",
        "i" = "Nearest balanced values: {lo_s} or {hi_s}."
      ))
    }
    if (n_item %% design$k_item != 0L) {
      lo_i <- max(design$k_item, as.integer(floor(n_item / design$k_item)) * design$k_item)
      hi_i <- as.integer(ceiling(n_item / design$k_item)) * design$k_item
      cli::cli_abort(c(
        "{.arg n_item} ({n_item}) must be a multiple of item-list balance factor {.val {design$k_item}}.",
        "i" = "Nearest balanced values: {lo_i} or {hi_i}."
      ))
    }
  } else {
    n_subj <- as.integer(round(n_subj / design$k_subj) * design$k_subj)
    n_item <- as.integer(round(n_item / design$k_item) * design$k_item)
  }

  # Partition subjects into between-subject groups and Latin-square lists
  subj_ids <- seq_len(n_subj)
  bs_group_s <- if (design$n_bs_cells > 1L) {
    ((subj_ids - 1L) %% design$n_bs_cells) + 1L
  } else {
    rep.int(1L, n_subj)
  }
  ls_list_s <- if (design$n_ls_lists > 1L) {
    (((subj_ids - 1L) %/% design$n_bs_cells) %% design$n_ls_lists) + 1L
  } else {
    rep.int(1L, n_subj)
  }

  # Partition items (or testlets, with items nested inside testlets)
  n_passages <- n_item %/% design$testlet_size
  item_ids <- seq_len(n_item)
  testlet_of_item <- ((item_ids - 1L) %/% design$testlet_size) + 1L

  bi_group_p <- if (design$n_bi_cells > 1L) {
    ((seq_len(n_passages) - 1L) %% design$n_bi_cells) + 1L
  } else {
    rep.int(1L, n_passages)
  }
  ls_set_p <- if (design$n_ls_lists > 1L) {
    (((seq_len(n_passages) - 1L) %/% design$n_bi_cells) %% design$n_ls_lists) + 1L
  } else {
    rep.int(1L, n_passages)
  }

  bi_group_i <- bi_group_p[testlet_of_item]
  ls_set_i <- ls_set_p[testlet_of_item]

  # Build sub-grids for BS, BI, and LS factor levels
  bs_grid <- subfactor_grid(design$factors, design$between_subj)
  bi_grid <- subfactor_grid(design$factors, design$between_item)
  ls_grid <- subfactor_grid(design$factors, design$ls_factors)

  # Map (bs_idx, bi_idx, ls_idx) -> cell_id in design$cells
  cell_lookup <- build_cell_lookup(design, bs_grid, bi_grid, ls_grid)

  m <- design$items_per_subject
  if (!is.null(m) && m > n_item) {
    cli::cli_abort("{.arg n_item} must be at least {.arg items_per_subject} ({m}).")
  }
  if (!is.null(m) && m < n_item) {
    if (uses_box_muller()) {
      return(isolated_seeded_call("generate_design_schedule", environment(), match.call()))
    }
    # Draw whole passages, with ordinary items as passages of size one.
    size <- design$testlet_size
    passages <- with_rng_stream(design$item_seed,
      replicate(n_subj, sample.int(n_passages, m %/% size)))
    selected <- rep((as.integer(passages) - 1L) * size, each = size) + seq_len(size)
    grid <- data.frame(subj_id = rep(subj_ids, each = m), item_id = selected)
  } else {
    grid <- expand.grid(subj_id = subj_ids, item_id = item_ids, KEEP.OUT.ATTRS = FALSE)
  }
  if (design$allocation == "crossed" && length(design$ls_factors) > 0L) {
    n_pair <- nrow(grid)
    ls_idx <- rep(seq_len(nrow(ls_grid)), each = n_pair)
    grid <- data.frame(subj_id = rep.int(grid$subj_id, nrow(ls_grid)),
                       item_id = rep.int(grid$item_id, nrow(ls_grid)))
    list_id <- rep.int(1L, nrow(grid))
  } else {
    ls_s <- ls_list_s[grid$subj_id]
    ls_i <- ls_set_i[grid$item_id]
    ls_idx <- if (design$n_ls_lists > 1L) {
      ((ls_s - 1L + ls_i - 1L) %% design$n_ls_lists) + 1L
    } else {
      rep.int(1L, nrow(grid))
    }
    list_id <- (bs_group_s[grid$subj_id] - 1L) * design$n_ls_lists + ls_s
  }

  bs_idx <- bs_group_s[grid$subj_id]
  bi_idx <- bi_group_i[grid$item_id]
  cell_id <- cell_lookup[cbind(bs_idx, bi_idx, ls_idx)]
  trials <- data.frame(
    subj = factor(grid$subj_id, levels = subj_ids),
    item = factor(grid$item_id, levels = item_ids),
    subj_id = grid$subj_id,
    item_id = grid$item_id,
    list_id = list_id,
    cell_id = cell_id
  )
  if (design$has_testlet) {
    trials$testlet_id <- testlet_of_item[grid$item_id]
    trials$testlet <- factor(trials$testlet_id, levels = seq_len(n_passages))
  }
  for (fn in design$factor_names) {
    trials[[fn]] <- design$cells[[fn]][cell_id]
  }

  if (!is.null(design$order_seed)) {
    if (uses_box_muller()) return(isolated_seeded_call("generate_design_schedule", environment(), match.call()))
    trials <- with_rng_stream(design$order_seed, order_trials(trials, design))
  }
  m_person <- nrow(trials) %/% n_subj
  trials$trial_position <- as.integer(stats::ave(seq_len(nrow(trials)), trials$subj_id, FUN = seq_along))
  trials$trial_id <- (trials$subj_id - 1L) * m_person + trials$trial_position
  trials$block_id <- if (is.null(design$block_size)) 1L else
    1L + (trials$trial_position - 1L) %/% design$block_size
  id_chk <- assess_trial_identifiability(cell_id, design)
  eff_m <- if (!is.null(m) && m < n_item) m else NULL
  eff_seed <- if (!is.null(m) && m < n_item) design$item_seed else NULL
  schedule <- list(
    trials = trials,
    n_subj = n_subj,
    n_item = n_item,
    n_testlet = if (design$has_testlet) n_passages else 0L,
    has_testlet = design$has_testlet,
    testlet_size = design$testlet_size,
    n_cells = design$n_cells,
    allocation = design$allocation,
    between_subj = design$between_subj,
    between_item = design$between_item,
    within_subj = design$within_subj,
    within_item = design$within_item,
    ls_factors = design$ls_factors,
    items_per_subject = eff_m,
    item_seed = eff_seed, order_seed = design$order_seed,
    block_size = design$block_size, max_run = design$max_run,
    position_balance = isTRUE(design$position_balance),
    transition_balance = isTRUE(design$transition_balance),
    trials_per_pair = design$trials_per_pair,
    factor_names = design$factor_names,
    cells = design$cells[, c(design$factor_names, "cell_name", "cell_id"), drop = FALSE],
    n_trials_full = nrow(trials),
    n_trials_scheduled = nrow(trials),
    n_trials_expected = compute_expected_trials(design, n_subj, n_item),
    identifiable = id_chk$ok,
    missing_cells = id_chk$missing_cells,
    identifiability_reason = id_chk$reason
  )
  if (diagnostics) {
    components <- if (is.null(m) || m == n_item) rep.int(1L, n_item) else {
      item_components(trials, n_item)
    }
    schedule$item_exposure <- data.frame(item_id = item_ids,
      n_scheduled = tabulate(trials$item_id, n_item), component = components)
    schedule$cell_exposure <- data.frame(
      cell_id = seq_len(design$n_cells),
      cell_name = as.character(design$cells$cell_name),
      n_scheduled = id_chk$cell_counts,
      stringsAsFactors = FALSE
    )
  }
  structure(stamp_schedule(schedule), class = "glmmplanr_schedule")
}

# Identify the actual assignments, including wave membership and factor labels.
# The order of the rows in a file is immaterial when the trial identifiers match.
schedule_key <- function(schedule) {
  tr <- schedule$trials
  ix <- order(tr$trial_id)
  fields <- c("trial_id", "subj_id", "item_id", "list_id", "cell_id", "trial_position",
              "block_id", intersect(c("testlet_id", "first_look"), names(tr)), schedule$factor_names)
  columns <- lapply(tr[fields], function(x) {
    if (is.factor(x) || is.character(x)) enc2utf8(as.character(x[ix])) else x[ix]
  })
  paste0("s-", rlang::hash(columns))
}

stamp_schedule <- function(schedule) {
  schedule$schedule_id <- schedule_key(schedule)
  schedule$trials$schedule_id <- schedule$schedule_id
  schedule
}

check_schedule_key <- function(schedule) {
  if (is.null(schedule$schedule_id) || is.null(schedule$trials$schedule_id) ||
      !isTRUE(all(schedule$trials$schedule_id == schedule$schedule_id)) ||
      !identical(schedule_key(schedule), schedule$schedule_id)) {
    cli::cli_abort("Schedule assignments changed or schedule_id is missing. Regenerate the schedule.")
  }
}

assess_trial_identifiability <- function(cell_id, design, X = NULL) {
  n_cells <- design$n_cells
  if (!length(cell_id)) {
    return(list(
      ok = FALSE,
      cell_counts = integer(n_cells),
      missing_cells = as.character(design$cells$cell_name),
      reason = "Observed trials omit required design cells."
    ))
  }
  counts <- tabulate(cell_id, nbins = n_cells)
  present <- counts > 0L
  if (!all(present)) {
    missing_nms <- as.character(design$cells$cell_name[!present])
    return(list(
      ok = FALSE,
      cell_counts = counts,
      missing_cells = missing_nms,
      reason = sprintf(
        "Observed trials omit required design cells (%s).",
        paste(missing_nms, collapse = ", ")
      )
    ))
  }
  X_chk <- if (is.null(X)) design$X_cells[which(present), , drop = FALSE] else X
  if (nrow(X_chk) < ncol(X_chk) || qr(X_chk)$rank < ncol(X_chk)) {
    return(list(
      ok = FALSE,
      cell_counts = counts,
      missing_cells = character(0),
      reason = "Fixed-effect model matrix is rank-deficient on observed trials."
    ))
  }
  list(
    ok = TRUE,
    cell_counts = counts,
    missing_cells = character(0),
    reason = NULL
  )
}

item_components <- function(trials, n_item) {
  parent <- seq_len(n_item)
  root <- function(i) {
    while (parent[i] != i) i <- parent[i]
    i
  }
  for (items in split(trials$item_id, trials$subj_id)) {
    roots <- unique(vapply(unique(items), root, integer(1)))
    parent[roots] <- min(roots)
  }
  vapply(seq_len(n_item), root, integer(1))
}

compute_scheduled_trials <- function(design, n_subj, n_item) {
  if (!inherits(design, "glmmplanr_design")) {
    cli::cli_abort("{.arg design} must be a {.cls glmmplanr_design} object.")
  }
  for (x in list(n_subj, n_item)) {
    if (!is.numeric(x) || !is.null(dim(x)) || !length(x) ||
        any(!is.finite(x) | x < 1 | x > .Machine$integer.max | x != floor(x)))
      cli::cli_abort("Participant and item counts must be positive integers.")
  }
  if (length(n_subj) != length(n_item) && min(length(n_subj), length(n_item)) != 1L)
    cli::cli_abort("Use equal lengths or a single common count.")
  mult <- if (!is.null(design$trials_per_pair)) design$trials_per_pair else 1L
  if (!is.null(design$items_per_subject)) {
    if (any(n_item < design$items_per_subject)) {
      cli::cli_abort("{.arg n_item} must be at least {.arg items_per_subject} ({design$items_per_subject}).")
    }
    n_item <- rep.int(design$items_per_subject, length(n_item))
  }
  counts <- as.numeric(n_subj) * as.numeric(n_item) * as.numeric(mult)
  if (any(counts > .Machine$integer.max)) cli::cli_abort("Too many scheduled trials.")
  as.integer(round(counts))
}

compute_expected_trials <- function(design, n_subj, n_item) {
  sched <- compute_scheduled_trials(design, n_subj, n_item)
  as.integer(round(as.numeric(sched) * (1 - design$attrition) * (1 - dropout_rate(design))))
}

dropout_rate <- function(design) {
  if (is.null(design$participant_dropout)) 0 else design$participant_dropout
}

observed_trials <- function(design, subj_id, n_subj) {
  dropout <- dropout_rate(design)
  if (dropout == 0 && design$attrition == 0) return(NULL)
  retained <- if (dropout > 0) (stats::runif(n_subj) >= dropout)[subj_id] else TRUE
  if (design$attrition > 0) return(retained & stats::runif(length(subj_id)) >= design$attrition)
  retained
}

subfactor_grid <- function(factors, sub_names) {
  if (length(sub_names) == 0L) {
    return(data.frame(row.names = 1L))
  }
  rev_sub <- rev(factors[sub_names])
  g <- expand.grid(rev_sub, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  g[, sub_names, drop = FALSE]
}

build_cell_lookup <- function(design, bs_grid, bi_grid, ls_grid) {
  if (!length(design$factor_names)) return(array(1L, dim = c(1L, 1L, 1L)))
  n_bs <- nrow(bs_grid)
  n_bi <- nrow(bi_grid)
  n_ls <- nrow(ls_grid)
  arr <- array(0L, dim = c(n_bs, n_bi, n_ls))
  cells_chr <- as.data.frame(
    lapply(design$cells[, design$factor_names, drop = FALSE], as.character),
    stringsAsFactors = FALSE
  )
  key_cells <- apply(cells_chr, 1L, paste, collapse = "\r")

  for (a in seq_len(n_bs)) {
    for (b in seq_len(n_bi)) {
      for (c_idx in seq_len(n_ls)) {
        vals <- character(length(design$factor_names))
        names(vals) <- design$factor_names
        for (fn in design$between_subj) vals[fn] <- bs_grid[a, fn]
        for (fn in design$between_item) vals[fn] <- bi_grid[b, fn]
        for (fn in design$ls_factors)   vals[fn] <- ls_grid[c_idx, fn]
        k <- paste(vals, collapse = "\r")
        arr[a, b, c_idx] <- match(k, key_cells)
      }
    }
  }
  arr
}

#' Print or Summarize a Planning Object
#'
#' The print methods display the design, calibration, target, or selected plan.
#' A plan summary also displays available response-pattern counts, verified
#' designs, and sensitivity results. When no GLMM design qualifies, the
#' printout distinguishes insufficient valid fits, unresolved intervals
#' and upper bounds below target. Each design counts once, using the
#' limiting scenario in a search with multiple scenarios.
#' @name print.glmmplanr_design
#' @param x,object A design, calibrated generator, generator check, target
#'   specification, or planning result of the corresponding class.
#' @param ... Reserved for method extensions.
#' @return The input object with its original class, invisibly.
#' @examples
#' des <- design_crossed(list(condition = c("a", "b")))
#' print(des)
#' # The two lists require even participant and item counts here.
#' # The random-effect formulas show possible terms. Calibrate their SDs separately.
#' @export
print.glmmplanr_design <- function(x, ...) {
  cli::cli_h2("glmmplanr Experimental Design")
  fac_desc <- vapply(
    x$factor_names,
    function(fn) sprintf("%s (%s) [%s-participant, %s-item]", fn,
                         paste(x$factors[[fn]], collapse = ", "),
                         if (fn %in% x$between_subj) "between" else "within",
                         if (fn %in% x$between_item) "between" else "within"),
    character(1L)
  )
  alloc_note <- if (length(x$factor_names) == 0L) {
    "single cell; intercept-only"
  } else if (x$trials_per_pair > 1L) {
    sprintf("each assigned item appears %d times per participant", x$trials_per_pair)
  } else if (!is.null(x$items_per_subject)) {
    "each assigned item appears once per participant"
  } else if (length(x$ls_factors) > 0L) {
    sprintf("each participant sees each item once; %d lists rotate within-pair conditions", x$n_ls_lists)
  } else if (length(x$between_subj) > 0L && length(x$between_item) == 0L) {
    "participants partitioned into groups; common item bank"
  } else if (length(x$between_item) > 0L && length(x$between_subj) == 0L) {
    "items partitioned into groups; participants see all items"
  } else {
    "participants and items partitioned by between-unit factors"
  }
  cli::cli_ul(c(
    if (length(fac_desc)) "Factors ({length(x$factor_names)}): {paste(fac_desc, collapse = ' x ')}" else "Intercept-only design",
    "Allocation: {.val {x$allocation}} ({x$n_cells} cells; {alloc_note})",
    "Cell names for {.arg cell_probs}: {.val {x$cells$cell_name}}",
    "Balanced sample-size multiples: n_subj = {x$k_subj}k, n_item = {x$k_item}m",
    if (isTRUE(x$transition_balance)) "Positions and first-order transitions balanced across complete sessions (at least four items)",
    if (!is.null(x$items_per_subject)) "Items drawn per participant: {x$items_per_subject} (allocation seed {x$item_seed})",
    if (x$has_testlet) "Testlet nesting: {x$testlet_size} items per passage/testlet",
    "Factor coding: {.val {x$contrast}} | Trial missingness: {round(x$attrition * 100, 1)}% | Participant dropout: {round(dropout_rate(x) * 100, 1)}%",
    "Fixed formula: {.code {deparse1(x$fixed_rhs)}}",
    "Subject RE: {.code {deparse1(x$subj_rhs)}} | Item RE: {.code {deparse1(x$item_rhs)}}"
  ))
  invisible(x)
}
