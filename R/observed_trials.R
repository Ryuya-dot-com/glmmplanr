prepare_observed_trials <- function(data, design, response, participant, item, testlet) {
  if (!is.data.frame(data) || anyDuplicated(names(data))) {
    cli::cli_abort("{.arg data} must be a data frame with unique column names.")
  }
  column <- function(name) {
    if (!is.character(name) || length(name) != 1L || is.na(name) || !name %in% names(data)) {
      cli::cli_abort("Missing or invalid data column: {.val {name}}.")
    }
    data[[name]]
  }
  y <- column(response)
  people <- column(participant)
  items <- column(item)
  patterns <- response_patterns(y, people, items)
  keep <- !is.na(y)
  if (!any(keep)) cli::cli_abort("At least one observed binary response is required.")
  trials <- data.frame(y = as.integer(y[keep]), subj_id = as.integer(as.factor(people))[keep],
                       item_id = as.integer(as.factor(items))[keep],
                       cell_id = observed_cell_ids(data[keep, , drop = FALSE], design))
  if (design$has_testlet) {
    passage <- column(testlet)[keep]
    if (!(is.factor(passage) || is.character(passage) || is.numeric(passage)) ||
        !is.null(dim(passage)) || anyNA(passage)) {
      cli::cli_abort("Supply one passage identifier for each observed response.")
    }
    trials$testlet_id <- as.integer(as.factor(passage))
    if (anyDuplicated(unique(trials[c("item_id", "testlet_id")])$item_id)) {
      cli::cli_abort("Each observed item must belong to exactly one passage.")
    }
  }
  for (name in design$between_subj) {
    check_observed_assignment(trials$subj_id, design$cells[[name]][trials$cell_id], name, "participant")
  }
  for (name in design$between_item) {
    check_observed_assignment(trials$item_id, design$cells[[name]][trials$cell_id], name, "item")
  }
  labels <- list(participant = as.character(people[keep]), item = as.character(items[keep]))
  list(trials = trials, rows = which(keep), labels = labels, patterns = patterns)
}

observed_cell_ids <- function(data, design) {
  factors <- design$factor_names
  if ("cell_id" %in% names(data)) {
    id <- data[["cell_id"]]
    if (!is.numeric(id) || !is.null(dim(id)) || anyNA(id) || any(!id %in% seq_len(design$n_cells))) {
      cli::cli_abort("{.field cell_id} must index rows of the design cell table.")
    }
  } else {
    missing <- setdiff(factors, names(data))
    if (length(missing)) cli::cli_abort("Supply design factor columns {.val {missing}} or {.field cell_id}.")
    id <- rep(1L, nrow(data))
    for (name in factors) {
      levels <- design$factors[[name]]
      code <- match(as.character(data[[name]]), levels)
      if (anyNA(code)) cli::cli_abort("Unknown or missing level of design factor {.field {name}}.")
      # The last factor varies fastest in the design cell table.
      id <- (id - 1L) * length(levels) + code
    }
  }
  for (name in intersect(factors, names(data))) {
    values <- as.character(data[[name]])
    if (anyNA(values) || !all(values == as.character(design$cells[[name]][id]))) {
      cli::cli_abort("Design factor {.field {name}} disagrees with {.field cell_id}.")
    }
  }
  as.integer(id)
}

check_observed_assignment <- function(id, value, name, unit) {
  if (any(value != value[match(id, id)])) {
    cli::cli_abort("Design factor {.field {name}} must be constant within each {unit}.")
  }
}
