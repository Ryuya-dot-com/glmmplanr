# Cache the planned multiplicities across replications. A deliberate change
# to the sampling process is allowed, but flag its first occurrence per run.
custom_trial_check <- function(planned) {
  warned <- FALSE
  keys <- function(x) paste(x$subj_id, x$item_id, x$cell_id)
  planned_keys <- keys(planned)
  ids <- unique(planned_keys)
  counts <- tabulate(match(planned_keys, ids), length(ids))
  function(df) {
    if (warned || !nrow(df)) return(invisible(NULL))
    if (identical(df$subj_id, planned$subj_id) && identical(df$item_id, planned$item_id) &&
        identical(df$cell_id, planned$cell_id)) return(invisible(NULL))
    at <- match(keys(df), ids)
    extra <- sum(is.na(at)) + sum(pmax(tabulate(at, length(ids)) - counts, 0L))
    if (extra > 0L) {
      warned <<- TRUE
      cli::cli_warn(c(
        "{.arg data_fn} returned {extra} excess trial row{?s} for the scheduled subject, item and cell combinations.",
        "i" = "Check for duplicated responses or unplanned assignments. Repeated rows can narrow intervals and inflate detection rates.",
        "i" = "All rows are included. This warning shows the first affected replication."
      ))
    }
  }
}

validate_custom_data <- function(df_b, schedule, check_trials = custom_trial_check(schedule$trials)) {
  if (!is.data.frame(df_b)) {
    cli::cli_abort("{.arg data_fn} must return a {.cls data.frame}.")
  }
  if (!("y" %in% names(df_b))) {
    cli::cli_abort("{.arg data_fn} must return a {.cls data.frame} containing a binary {.field y} column.")
  }
  y_raw <- df_b$y
  if (is.factor(y_raw) || !is.null(dim(y_raw)) || !(is.numeric(y_raw) || is.logical(y_raw))) {
    cli::cli_abort(
      "{.field y} returned by {.arg data_fn} must be a numeric/integer 0/1 (or logical) vector, not {.cls {class(y_raw)[1L]}}."
    )
  }
  if (nrow(df_b) > 0L) {
    if (anyNA(y_raw) || (is.numeric(y_raw) && any(!is.finite(y_raw) | !(y_raw %in% c(0, 1))))) {
      cli::cli_abort("{.field y} returned by {.arg data_fn} must contain only 0 and 1 values.")
    }
    df_b$y <- as.integer(y_raw)
  } else {
    df_b$y <- integer(0)
  }
  recover_scheduled_id <- function(col_val, sched_col, sched_ids, n_units, col_nm, id_nm) {
    if (length(col_val) == 0L) return(integer(0))
    lbl <- as.character(col_val)
    if (anyNA(lbl) || any(!nzchar(lbl))) {
      cli::cli_abort(
        "{.field {col_nm}} returned by {.arg data_fn} cannot contain missing or empty labels."
      )
    }
    sched_lbl <- as.character(sched_col)
    m <- match(lbl, sched_lbl)
    out_id <- sched_ids[m]
    if (anyNA(out_id) && is.factor(sched_col) && length(levels(sched_col)) == n_units) {
      miss <- is.na(out_id)
      out_id[miss] <- match(lbl[miss], levels(sched_col))
    }
    if (anyNA(out_id)) {
      bad_u <- unique(lbl[is.na(out_id)])
      cli::cli_abort(c(
        "{.field {col_nm}} returned by {.arg data_fn} contains label(s) not present in {.code schedule$trials${col_nm}}: {.val {bad_u}}.",
        "i" = "Retain {.field {id_nm}} from {.code schedule$trials} or match scheduled {.field {col_nm}} labels."
      ))
    }
    as.integer(out_id)
  }

  if (!("subj_id" %in% names(df_b)) && ("subj" %in% names(df_b))) {
    df_b$subj_id <- recover_scheduled_id(
      df_b$subj, schedule$trials$subj, schedule$trials$subj_id, schedule$n_subj, "subj", "subj_id"
    )
  }
  if (!("item_id" %in% names(df_b)) && ("item" %in% names(df_b))) {
    df_b$item_id <- recover_scheduled_id(
      df_b$item, schedule$trials$item, schedule$trials$item_id, schedule$n_item, "item", "item_id"
    )
  }
  req_cols <- c("subj_id", "item_id", "cell_id")
  missing_cols <- setdiff(req_cols, names(df_b))
  if (length(missing_cols) > 0L) {
    cli::cli_abort(
      "{.arg data_fn} output is missing required column(s): {.val {missing_cols}}. Start from {.code schedule$trials} or {.code simulate(dgp, schedule = schedule)[[1]]}."
    )
  }
  check_id <- function(name, upper) {
    id <- df_b[[name]]
    if (!is.numeric(id) || any(!is.finite(id)) ||
        any(id != floor(id) | id < 1 | id > upper)) {
      cli::cli_abort("{.field {name}} returned by {.arg data_fn} must contain integer IDs in 1..{upper}.")
    }
    as.integer(id)
  }
  df_b$subj_id <- check_id("subj_id", schedule$n_subj)
  df_b$item_id <- check_id("item_id", schedule$n_item)
  n_cells <- if (is.null(schedule$n_cells)) max(schedule$trials$cell_id) else schedule$n_cells
  df_b$cell_id <- check_id("cell_id", n_cells)
  if (!("subj" %in% names(df_b)) && ("subj_id" %in% names(df_b))) {
    df_b$subj <- factor(sprintf("S%04d", as.integer(df_b$subj_id)))
  }
  if (!("item" %in% names(df_b)) && ("item_id" %in% names(df_b))) {
    df_b$item <- factor(sprintf("I%04d", as.integer(df_b$item_id)))
  }
  if (!is.null(schedule$cells) && is.data.frame(schedule$cells) && !is.null(schedule$factor_names)) {
    for (fn in intersect(schedule$factor_names, names(df_b))) {
      exp_lv <- as.character(schedule$cells[[fn]][df_b$cell_id])
      act_lv <- as.character(df_b[[fn]])
      if (anyNA(act_lv) || any(act_lv != exp_lv)) {
        cli::cli_abort(
          "{.field {fn}} returned by {.arg data_fn} disagrees with {.field cell_id} in {.code schedule$cells}."
        )
      }
    }
  }
  if (isTRUE(schedule$n_testlet > 0L)) {
    expected <- schedule$trials$testlet_id[match(df_b$item_id, schedule$trials$item_id)]
    if (anyNA(expected) && !is.null(schedule$testlet_size) && schedule$testlet_size >= 1L) {
      expected[is.na(expected)] <- ((df_b$item_id[is.na(expected)] - 1L) %/% as.integer(schedule$testlet_size)) + 1L
    }
    if (anyNA(expected)) cli::cli_abort("Custom items must have a passage assignment in {.code schedule$trials}.")
    if (!is.null(df_b$testlet)) {
      labels <- as.character(schedule$trials$testlet)
      supplied <- schedule$trials$testlet_id[match(as.character(df_b$testlet), labels)]
      if (anyNA(supplied) || any(supplied != expected)) {
        cli::cli_abort("{.field testlet} must match the scheduled item-to-passage assignments.")
      }
    }
    if (is.null(df_b$testlet_id)) df_b$testlet_id <- expected
    df_b$testlet_id <- check_id("testlet_id", schedule$n_testlet)
    if (any(df_b$testlet_id != expected)) {
      cli::cli_abort("{.field testlet_id} must match the scheduled item-to-passage assignments.")
    }
    df_b$testlet <- factor(df_b$testlet_id, levels = seq_len(schedule$n_testlet))
  }
  check_trials(df_b)
  df_b
}
