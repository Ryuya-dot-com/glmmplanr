#' Write planned trials for jsPsych, PsychoPy or PCIbex
#'
#' Exports scheduled trials before any missingness. The manifest maps subject
#' slots to files or PCIbex groups. Assign each recruited participant to one
#' slot. Preserve the row order in the experiment. For PsychoPy use a sequential
#' loop with one repetition. PCIbex uses a single grouped CSV and a PennController
#' template. jsPsych 8 uses one JSON timeline per unit with timeline variables
#' and a JavaScript loader that binds the HTML keyboard response plugin.
#' The examples display `stimulus` (or the item ID) and wait for a key.
#' Adapt the examples for task-specific displays, scoring and breaks.
#'
#' @param schedule Result of [generate_design_schedule()] or the schedule
#'   stored by `evaluate_design(type = "sequential")`.
#' @param stimuli Optional data frame keyed uniquely by `item_id`, or by
#'   `item_id` and `cell_id`. All scheduled keys must match. Other columns
#'   are carried through (e.g. `stimulus`). Omit any private scoring columns.
#' @param format Output platform. JSON export requires the jsonlite package.
#' @param response_keys Optional vector of at least two distinct digits for a forced-choice
#'   task (e.g. 1:3). Restricts responses in the jsPsych and PCIbex loaders.
#'   CSV users must configure the keyboard themselves. The manifest records
#'   these keys. Keep the correct answers in a separate [score_schedule()] key.
#' @param path Output directory. Existing files are never replaced.
#' @param unit Default `"participant"` preserves every assignment. Use
#'   `"list"` only when ordered trials coincide for all members of each list.
#'   List files omit participant and global trial IDs. Record each assigned
#'   participant slot separately. To recover `trial_id` before scoring,
#'   match the recorded `schedule_id`, `subj_id` and `trial_position` to
#'   the original schedule. A list ID alone cannot identify a participant.
#' @param look Wave to release from a sequential plan. Required for multi-look
#'   schedules. Only trials with this `first_look` are written. Returning
#'   participants receive just the additions, and new participants receive
#'   all their trials to date. Use a fresh directory for each wave.
#'   With participant files, retain `schedule_id` and `trial_id` for scoring.
#' @return Invisibly, the participant manifest, also written as `manifest.csv`.
#'   For PCIbex, `pcibex_counter` is the zero-based index into the distinct
#'   group labels sorted as strings by PennController 2.0. Set the counter
#'   from this wave's manifest and verify the logged assignment.
#' @examples
#' # Try a four-word test in a temporary folder.
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       order_seed = 42)
#' schedule <- generate_design_schedule(des, 4, 4)
#' words <- data.frame(item_id = 1:4, stimulus = c("cat", "dog", "fox", "owl"))
#' folder <- tempfile()
#' manifest <- export_schedule(schedule, words, "psychopy", folder)
#' manifest
#' # Give each learner the file for their assigned slot. Keep its row order.
#' list.files(folder)
#' @export
export_schedule <- function(schedule, stimuli = NULL,
                            format = c("csv", "jspsych", "psychopy", "pcibex"),
                            path = "experiment", unit = c("participant","list"),
                            look = NULL, response_keys = NULL) {
  format <- match.arg(format)
  keys_allowed <- response_digits(response_keys)
  unit <- match.arg(unit)
  json <- format == "jspsych"
  if (json && !requireNamespace("jsonlite", quietly = TRUE)) cli::cli_abort("Install jsonlite for jsPsych.")
  if (!rlang::is_string(path) || !nzchar(trimws(path))) cli::cli_abort("Supply an output directory.")
  tr <- schedule$trials
  ids <- c("subj_id","item_id","cell_id","list_id","trial_id","trial_position","block_id")
  if (!is.data.frame(tr) || !all(ids %in% names(tr)) || !nrow(tr) || anyNA(tr[ids]) ||
      anyDuplicated(tr$trial_id) || !isTRUE(nrow(tr) == schedule$n_trials_scheduled) ||
      !setequal(tr$subj_id, seq_len(schedule$n_subj))) cli::cli_abort("Supply an intact schedule.")
  check_schedule_key(schedule)
  tr <- tr[order(tr$subj_id, tr$trial_position), setdiff(names(tr), c("subj","item","testlet")), drop=FALSE]
  if (any(tr$trial_position != sequence(tabulate(tr$subj_id))) ||
      anyDuplicated(unique(tr[c("subj_id","list_id")])$subj_id)) cli::cli_abort("Invalid positions or list assignments.")
  if (is.null(look) && length(unique(tr$first_look)) > 1L)
    cli::cli_abort("Choose a look to release one wave of the sequential schedule.")
  if (!is.null(look)) {
    look <- validate_positive_int(look, "look")
    if (!look %in% tr$first_look) cli::cli_abort("Unknown look in this schedule.")
    tr <- tr[tr$first_look == look, , drop = FALSE]
  }
  if (!is.null(stimuli)) {
    if (!is.data.frame(stimuli) || !"item_id" %in% names(stimuli) || anyDuplicated(names(stimuli)))
      cli::cli_abort("Supply a stimulus table with unique column names and item_id.")
    keys <- intersect(c("item_id","cell_id"), names(stimuli))
    fields <- setdiff(names(stimuli), keys)
    if (any(fields %in% names(tr))) cli::cli_abort("Duplicate schedule column.")
    at <- match_stimuli(tr, stimuli)
    for (name in fields) tr[[name]] <- stimuli[[name]][at]
  }
  if (anyNA(tr) || !all(vapply(tr, function(x) {
    is.null(dim(x)) && (is.character(x) || is.factor(x) || is.logical(x) ||
      (is.numeric(x) && all(is.finite(x))))
  }, logical(1)))) cli::cli_abort("Export columns must be complete, finite, simple vectors.")
  if (format == "psychopy" && any(!grepl("^[a-zA-Z_][a-zA-Z0-9_]*$", names(tr))))
    cli::cli_abort("Use valid PsychoPy variable names for all columns.")
  if (format == "pcibex" && any(tolower(names(tr)) %in% c("group","list")))
    cli::cli_abort("Group and List are reserved by PCIbex.")
  if ((json || format == "pcibex") && !"stimulus" %in% names(tr)) tr$stimulus <- as.character(tr$item_id)
  manifest <- unique(tr[intersect(c("subj_id","list_id","schedule_id","first_look"), names(tr))])
  manifest$group <- if (unit == "list") manifest$list_id else manifest$subj_id
  if (format == "pcibex") {
    labels <- as.character(manifest$group)
    manifest$pcibex_counter <- match(labels, sort(unique(labels), method = "radix")) - 1L
  }
  manifest$file <- if (format == "pcibex") "trials.csv" else
    paste0(unit, "-", manifest$group, if (json) ".json" else ".csv")
  manifest$position_balance <- isTRUE(schedule$position_balance)
  manifest$transition_balance <- isTRUE(schedule$transition_balance)
  if (length(keys_allowed)) manifest$response_keys <- paste(keys_allowed, collapse = " ")
  for (field in c("item_seed","order_seed","block_size","max_run"))
    manifest[[field]] <- if (is.null(schedule[[field]])) NA_integer_ else schedule[[field]]
  if (unit == "list") {
    counts <- tabulate(match(tr$subj_id, manifest$subj_id))
    if (any(tapply(counts,manifest$list_id,function(n) length(unique(n)) > 1L)))
      cli::cli_abort("Participants in the same list differ. Export by participant.")
    tr$trial_id <- NULL
    first <- manifest$subj_id[match(tr$list_id, manifest$list_id)]
    reference <- match(paste(first,tr$trial_position), paste(tr$subj_id,tr$trial_position))
    if (anyNA(reference) || !all(vapply(tr[setdiff(names(tr),"subj_id")],
        function(x) all(x == x[reference]), logical(1)))) {
      cli::cli_abort("Participants in the same list differ. Export by participant.")
    }
    tr <- tr[tr$subj_id == first, , drop=FALSE]
    tr$subj_id <- NULL
  }
  group <- if (unit == "list") tr$list_id else tr$subj_id
  loader <- switch(format, jspsych = "timeline.js", pcibex = "template.js")
  files <- c("manifest.csv", unique(manifest$file), loader)
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) cli::cli_abort("Cannot create output directory.")
  if (any(file.exists(file.path(path, files)))) cli::cli_abort("Use a fresh path. Output files already exist.")
  csv <- function(x, name) utils::write.csv(x, file.path(path,name), row.names = FALSE, fileEncoding = "UTF-8", na = "")
  if (format == "pcibex") {
    csv(data.frame(Group = group, tr, check.names = FALSE), "trials.csv")
    writeLines(c(
      'PennController.ResetPrefix(null);',
      'Sequence("trial");',
      'Template(GetTable("trials.csv").setGroupColumn("Group"), row =>',
      '  newTrial("trial",',
      '    newText("stimulus", row.stimulus).print(),',
      sprintf('    newKey("answer", "%s").log().wait()', paste(keys_allowed, collapse = "")),
      '  ).log("slot", row.Group).log("item_id", row.item_id)',
      '   .log("cell_id", row.cell_id).log("trial_position", row.trial_position)',
      '   .log("schedule_id", row.schedule_id)',
      if (unit == "participant") '   .log("subj_id", row.subj_id).log("trial_id", row.trial_id)',
      if ("first_look" %in% names(tr)) '   .log("first_look", row.first_look)',
      ');'), file.path(path,loader))
  } else {
    file_by_group <- stats::setNames(manifest$file, manifest$group)
    for (ix in split(seq_along(group), group)) {
      rows <- tr[ix, , drop = FALSE]
      name <- file_by_group[[as.character(group[ix[1L]])]]
      if (json) {
        node <- list(timeline = list(list(type = "html-keyboard-response")),
                     timeline_variables = rows, randomize_order = FALSE)
        jsonlite::write_json(list(node), file.path(path,name), auto_unbox = TRUE,
                             dataframe = "rows", digits = NA, pretty = TRUE)
      } else csv(rows, name)
    }
    if (json) writeLines(c(
      'async function loadTimeline(jsPsych, url, plugin = jsPsychHtmlKeyboardResponse) {',
      '  const res = await fetch(url);',
      '  if (!res.ok) throw new Error("Cannot load schedule " + url);',
      '  const timeline = await res.json();',
      '  for (const node of timeline) {',
      '    node.timeline[0] = { type: plugin, save_timeline_variables: true,',
      if (length(keys_allowed))
        sprintf('      choices: %s,', jsonlite::toJSON(keys_allowed, auto_unbox = FALSE)),
      '      on_finish: data => {',
      '        for (const field of ["schedule_id","trial_id","subj_id","item_id","cell_id","trial_position","first_look"]) {',
      '          if (field in data.timeline_variables) data[field] = data.timeline_variables[field];',
      '        }',
      '      },',
      '      stimulus: () => String(jsPsych.evaluateTimelineVariable("stimulus")) };',
      '  }',
      '  return timeline;',
      '}'), file.path(path,loader))
  }
  rownames(manifest) <- NULL
  csv(manifest, "manifest.csv")
  invisible(manifest)
}

match_schedule_rows <- function(schedule, responses, look, value) {
  check_schedule_key(schedule)
  tr <- schedule$trials
  if (!is.null(tr$first_look)) {
    if (is.null(look) || !look %in% tr$first_look) cli::cli_abort("Supply a valid cumulative look.")
    tr <- tr[tr$first_look <= look,,drop=FALSE]
  } else if (!is.null(look)) cli::cli_abort("Use look only with a sequential schedule.")
  if (!is.data.frame(responses) || !all(c("trial_id",value) %in% names(responses)) ||
      anyDuplicated(names(responses)) || anyDuplicated(responses$trial_id) ||
      !setequal(responses$trial_id,tr$trial_id))
    cli::cli_abort("Supply one row per scheduled trial_id with {value}, using NA for missing responses.")
  if (!"schedule_id" %in% names(responses) ||
      !isTRUE(all(as.character(responses$schedule_id) == schedule$schedule_id)))
    cli::cli_abort("Use the schedule_id recorded during presentation of this schedule.")
  at <- match(tr$trial_id,responses$trial_id)
  for (nm in intersect(names(tr),names(responses))) {
    if (!identical(as.character(tr[[nm]]),as.character(responses[[nm]][at])))
      cli::cli_abort("Observed {.field {nm}} disagrees with the schedule.")
  }
  list(trials = tr, at = at)
}

response_digits <- function(x) {
  if (is.null(x)) return(NULL)
  if (!is.atomic(x) || !is.null(dim(x)) || length(x) < 2L || anyNA(x) ||
      any(!as.character(x) %in% as.character(0:9)) || anyDuplicated(as.character(x)))
    cli::cli_abort("Use at least two distinct single digits for response_keys.")
  as.character(x)
}

#' Score responses against the assigned schedule
#'
#' Use one row per planned trial, including missing responses. Only supply
#' trials up to and including the current look. Records are matched by trial
#' identifier and checked against the schedule identifier and any other
#' shared assignment fields. Keep the answer key separate from participant
#' files. A schedule identifier authenticates neither stimuli nor answers.
#' @param schedule Fixed schedule or the saved sequential plan's schedule.
#' @param responses Data frame with `schedule_id`, `trial_id` and `response`.
#'   Represent nonresponse explicitly by `NA`. Codes are compared as strings,
#'   case sensitively, without trimming. Blank codes are rejected.
#' @param answer_key Data frame with `item_id` and `correct_response`, optionally
#'   also `cell_id` when the answer depends on condition. Each scheduled
#'   item or item-cell pair must match exactly one answer.
#' @param look Required for a sequential schedule. Unlike [export_schedule()],
#'   scoring uses all waves up to and including this look.
#' @param response_keys Optional vector of at least two distinct digits, e.g.
#'   `1:3`. These must cover both observed responses and correct answers.
#' @return Trials in schedule order with `response` and binary `y` (`NA` if missing),
#'   suitable for [analyze_sequential_look()].
#' @examples
#' schedule <- generate_design_schedule(design_crossed(list()), 2, 2)
#' responses <- schedule$trials[c("schedule_id", "trial_id")]
#' responses$response <- c("1", "3", NA, "2")
#' answers <- data.frame(item_id = 1:2, correct_response = c("1", "2"))
#' scored <- score_schedule(schedule, responses, answers, response_keys = 1:3)
#' scored[c("trial_id", "item_id", "response", "y")]
#' # A wrong key scores 0. A missing response keeps its trial row and y = NA.
#' @export
score_schedule <- function(schedule, responses, answer_key, look = NULL,
                           response_keys = NULL) {
  if (!is.null(look)) look <- validate_positive_int(look, "look")
  matched <- match_schedule_rows(schedule, responses, look, "response")
  tr <- matched$trials
  if ("response" %in% names(tr)) cli::cli_abort("Use a factor name other than response for scoring.")
  if (!is.data.frame(answer_key) || anyDuplicated(names(answer_key)) ||
      !all(c("item_id", "correct_response") %in% names(answer_key)))
    cli::cli_abort("Supply an answer_key with item_id and correct_response.")
  at <- match_stimuli(tr, answer_key)
  allowed <- response_digits(response_keys)
  codes <- function(x, allow_na) {
    if (!(is.character(x) || is.factor(x) || is.numeric(x) || is.logical(x)) ||
        !is.null(dim(x)) || (!allow_na && anyNA(x)) ||
        (is.numeric(x) && any(is.infinite(x) | is.nan(x))))
      cli::cli_abort("Use simple response codes and complete correct answers.")
    x <- as.character(x)
    present <- x[!is.na(x)]
    if (any(!nzchar(trimws(present))) || (length(allowed) && !all(present %in% allowed)))
      cli::cli_abort("Blank or unexpected response code. Check response_keys and use NA for missing data.")
    x
  }
  tr$response <- codes(responses$response, TRUE)[matched$at]
  correct <- codes(answer_key$correct_response, FALSE)[at]
  tr$y <- as.integer(tr$response == correct)
  tr
}

match_stimuli <- function(tr, stimuli) {
  keys <- intersect(c("item_id", "cell_id"), names(stimuli))
  if (anyNA(stimuli[keys]) || !all(vapply(stimuli[keys], function(x)
      is.atomic(x) && is.null(dim(x)) && all(grepl("^[1-9][0-9]*$", as.character(x))), TRUE)))
    cli::cli_abort("Missing key or invalid item_id or cell_id.")
  key <- function(x) do.call(paste, c(unname(as.list(x[keys])), sep = "/"))
  k <- key(stimuli)
  at <- match(key(tr), k)
  if (anyDuplicated(k) || anyNA(at))
    cli::cli_abort("Each scheduled stimulus must match exactly one row.")
  at
}
