#' Public binary accuracy models for sensitivity analysis
#'
#' Separate crossed random-intercept refits of the public data of Hamada et al.
#' (Japanese university students, vocabulary recognition and recall), Senaldi
#' et al. (explicit novel-word learning, day one, first experimental response
#' per word in complete unambiguous sessions), and Balota et al. (English
#' Lexicon Project, word and nonword items with serial numbers divisible by
#' 100, excluding duplicated participant-item pairs). These examples describe
#' the selected populations, materials and scoring. They are not task norms.
#'
#' @seealso `reference_data(kind = "study")` for published condition effects and matched refits.
#' @param task Optional `"l2_vocabulary"`, `"3afc"` or `"lexical_decision"`.
#' @param format Optional format within a task. See the unfiltered table.
#' @return A data frame. `observed` is the proportion correct. `cell_probs`
#'   averages fitted probabilities over both random effects. Each row
#'   describes a task or format. `item_sd` measures spread across items.
#'   Calibrating a fixed bank requires individual item difficulties instead.
#'   The SDs are on the conditional logit scale. Their approximate SEs
#'   come from the observed Hessian. Each
#'   `*_prob_range` list column gives a central 95% interval varying only
#'   that random intercept at the fitted fixed intercept. These intervals
#'   exclude binomial noise and are not confidence intervals. The floor is
#'   one third only for 3AFC. Columns include counts, DOI, source URL, input
#'   hash and estimator version. For the populations and uncertainty of
#'   these estimates, see the public accuracy models section of
#'   `vignette("validation-and-scope", package = "glmmplanr")`.
#' @examples
#' ref <- reference_data(kind = "task", "l2_vocabulary", "recall")
#' g <- calibrate_dgp(design_crossed(list()), ref$cell_probs,
#'   chance = ref$chance, subj_sd = ref$subj_sd, item_sd = ref$item_sd)
#' ref$subj_prob_range[[1]]
#' @keywords internal
#' @usage NULL
#' @section Task arguments:
#' ```r
#' reference_data(kind = "task", task = NULL, format = NULL)
#' ```
parameter_reference <- function(task = NULL, format = NULL) {
  d <- utils::read.csv(system.file("extdata", "parameter_references.csv",
                                  package = "glmmplanr", mustWork = TRUE))
  for (arg in c("task", "format")) {
    value <- if (arg == "task") task else format
    if (!is.null(value)) {
      if (!rlang::is_string(value) || !value %in% d[[arg]]) {
        cli::cli_abort("Choose {.arg {arg}} from {.val {unique(d[[arg]])}}.")
      }
      d <- d[d[[arg]] == value, , drop = FALSE]
    }
  }
  d$subj_prob_range <- Map(c, d$subj_low, d$subj_high)
  d$item_prob_range <- Map(c, d$item_low, d$item_high)
  d
}

pilot_fit_error <- function(reason) {
  cli::cli_abort(c(
    "{reason}",
    "i" = "Check responses by condition and the random effects before using this fit.",
    "i" = "For a sensitivity analysis, use {.fn calibrate_dgp} with independently supported cell probabilities and ranges of variation. A failed fit cannot establish zero variation."
  ))
}

check_pilot_cells <- function(ids, design) {
  missing_cells <- design$cells$cell_name[tabulate(ids, design$n_cells) == 0L]
  if (length(missing_cells))
    cli::cli_abort(c(
      "Pilot data must represent every design cell.",
      "x" = "No observed responses for {.val {missing_cells}}.",
      "i" = "Check the condition labels and missing responses before fitting."
    ))
}

#' Convert a pilot or an existing crossed binary model into planning assumptions
#'
#' The fitted predictor and the two random-effect covariance matrices are
#' transformed onto the planning design's coding using the observed design
#' matrices. Gaussian integration gives the marginal probabilities used by
#' [calibrate_dgp()]. Every cell must be observed. The fit must have one
#' nonsingular random-effect term per grouping factor. Offsets, weights,
#' varying within-cell covariates, zero inflation and testlets are unsupported.
#' Changing the planned allocation requires compatible grouping and slopes.
#'
#' The pilot route fits the design's fixed effects and their interactions
#' with two random intercepts. Additional adjustment variables in the data
#' are ignored. Use the fit route to retain an adjusted predictor. Include
#' all predictors needed to identify the fitted value for each design cell.
#' Compare the printed source formula and observed pairs with the planned
#' presentations. Repeated observations in the pilot do not set the number
#' of presentations in a new schedule.
#'
#' If the pilot fit fails, check the number of observed responses in
#' each cell and whether any condition contains only successes or failures.
#' A singular fit can put a variance near zero even when the population
#' varies. To explore plausible alternatives, use [calibrate_dgp()] with
#' independent evidence for the cell probabilities and ranges of variation.
#' Compare several plausible scenarios before choosing an allocation.
#'
#' @param fit A converged binomial model from `lme4::glmer()` or `glmmTMB`.
#'   Use a logit link. In lme4, a fit with [mafc_binomial()] retains
#'   its guessing floor.
#' @param design A design from [design_crossed()].
#' @param participant,item Grouping column names in the model or data.
#' @param cell_probs Optional replacement marginal cell probabilities for a
#'   scientifically relevant effect, retaining pilot variability. Use
#'   [scenario_dgps()] to vary the effect or slope SDs. Small pilots can
#'   give unstable estimates. No estimation uncertainty is propagated.
#' @param trial_process Optional planning assumptions from [trial_process()].
#' @param data Pilot trial data with binary scores and design factors or cell IDs.
#' @param response Name of a numeric 0/1 or logical response column.
#'   Rows with missing responses are excluded from the pilot fit.
#' @param chance Guessing floor for the pilot model.
#' @inheritParams dgp_from_parameters
#' @return A calibrated DGP. `dgp_from(from = "pilot")` fits crossed random intercepts.
#'   Fit slopes explicitly and use `dgp_from(from = "fit")` when slopes are required.
#'   The `pilot` entry records the fitting engine, sample counts, fitted
#'   marginal probabilities and any replacement probabilities. The optional
#'   `source` and this summary carry through scenarios to [report_plan()].
#'   The model and individual responses are not stored.
#' @examples
#' d <- design_crossed(list(situ = c("other", "self")), "between_item")
#' # Use all responses from the first 48 participants for this illustration.
#' pilot <- subset(lme4::VerbAgg, id %in% levels(id)[1:48])
#' pilot <- transform(pilot, y = r2 == "Y")
#' g <- dgp_from_pilot(pilot, d, participant = "id", item = "item",
#'                     source = list(data = "VerbAgg, first 48 IDs", score = "r2 == Y"))
#' g$target_cell_probs
#' # Fit the same model directly. The two routes should give similar marginal
#' # probabilities, even if the factor coding differs.
#' fitted <- lme4::glmer(y ~ situ + (1 | id) + (1 | item),
#'                       data = pilot, family = stats::binomial())
#' predict(dgp_from_fit(fitted, d, participant = "id", item = "item"))
#' @export
#' @section Fit arguments:
#' ```r
#' dgp_from(from = "fit", fit, design, participant = "subj", item = "item",
#'   cell_probs = NULL, trial_process = NULL, source = NULL)
#' ```
dgp_from_fit <- function(fit, design, participant = "subj", item = "item",
                         cell_probs = NULL, trial_process = NULL, source = NULL) {
  check_parameter_source(source)
  if (!inherits(design, "glmmplanr_design") || design$has_testlet ||
      !rlang::is_string(participant) || !rlang::is_string(item) || participant == item) {
    cli::cli_abort("Supply a crossed design and distinct participant and item names.")
  }
  if (inherits(fit, "glmerMod")) {
    opt <- fit@optinfo
    if (lme4::isSingular(fit))
      pilot_fit_error("The pilot fit is singular. A variance or correlation is at its boundary.")
    if (!isTRUE(opt$conv$opt == 0) || length(opt$conv$lme4$messages) ||
        length(opt$warnings)) {
      pilot_fit_error("The pilot fit is nonconverged or has an optimizer warning.")
    }
    X <- lme4::getME(fit, "X")
    beta <- lme4::fixef(fit)
    V <- lme4::VarCorr(fit)
    Z <- lme4::getME(fit, "mmList")
  } else if (inherits(fit, "glmmTMB") && requireNamespace("glmmTMB", quietly = TRUE)) {
    b <- glmmTMB::fixef(fit)
    if (!isTRUE(fit$fit$convergence == 0) || !isTRUE(fit$sdr$pdHess))
      pilot_fit_error("The pilot model failed a convergence or curvature check.")
    if (length(b$zi) || length(glmmTMB::VarCorr(fit)$zi)) {
      cli::cli_abort("Supply a converged model without zero inflation.")
    }
    beta <- b$cond
    X <- glmmTMB::getME(fit, "X")
    V <- glmmTMB::VarCorr(fit)$cond
    sparse <- glmmTMB::getME(fit, "Z")
    # Each term repeats its q model columns once per grouping level.
    levels_n <- vapply(fit$modelInfo$reTrms$cond$flist, nlevels, integer(1))[names(V)]
    sizes <- vapply(V, ncol, integer(1))
    ends <- cumsum(levels_n * sizes)
    if (!isTRUE(sum(levels_n * sizes) == ncol(sparse))) cli::cli_abort("Unsupported random effects.")
    Z <- lapply(seq_along(V), function(i) {
      q <- sizes[i]
      from <- ends[i] - levels_n[i] * q
      vapply(seq_len(q), function(j) {
        cols <- from + j + (seq_len(levels_n[i]) - 1L) * q
        as.numeric(sparse[, cols, drop = FALSE] %*% rep(1, length(cols)))
      }, numeric(nrow(X)))
    })
  } else cli::cli_abort("Supply a binomial glmer or glmmTMB fit.")
  fam <- stats::family(fit)
  if (fam$family != "binomial" || !(fam$link == "logit" || startsWith(fam$link, "mafc_logit("))) {
    cli::cli_abort("Only binomial logit and mafc_binomial models are supported.")
  }
  chance <- if (fam$link == "logit") 0 else 2 * fam$linkinv(0) - 1
  mf <- stats::model.frame(fit)
  y <- stats::model.response(mf)
  binary <- if (is.factor(y)) nlevels(y) == 2L else all(y %in% 0:1)
  if (!is.null(stats::model.offset(mf)) || any(stats::model.weights(mf) != 1) ||
      !binary || !is.null(dim(y)) || length(V) != 2L ||
      !setequal(names(V), c(participant, item)) || !all(c(participant,item) %in% names(mf)) ||
      !is.null(attr(X,"col.dropped")) || any(!is.finite(beta))) {
    cli::cli_abort("Use unweighted binary trials, no offsets and one random term per participant and item group.")
  }
  cid <- observed_cell_ids(mf, design)
  first <- match(seq_len(design$n_cells), cid)
  if (anyNA(first)) check_pilot_cells(cid, design)
  for (name in design$between_subj) check_observed_assignment(mf[[participant]], design$cells[[name]][cid], name, "participant")
  for (name in design$between_item) check_observed_assignment(mf[[item]], design$cells[[name]][cid], name, "item")
  varies <- colSums(abs(X - X[first[cid], , drop = FALSE]) > 1e-9) > 0L
  if (any(varies)) {
    cli::cli_abort(c(
      "Fixed predictors must be constant within each design cell.",
      "x" = "Varying model columns: {.val {colnames(X)[varies]}}.",
      "i" = "Check the design factors. The pilot route would fit a new model."
    ))
  }
  mu <- as.numeric(X[first, , drop = FALSE] %*% beta)
  transform_group <- function(name, basis) {
    j <- match(name, names(V))
    z <- Z[[j]]
    A <- qr.solve(basis, z[first, , drop = FALSE])
    if (max(abs(basis[cid, , drop = FALSE] %*% A - z)) > 1e-8) {
      cli::cli_abort("Random predictors for {.val {name}} do not match the planned design.")
    }
    S <- A %*% V[[j]] %*% t(A)
    sd <- sqrt(pmax(0, diag(S)))
    active <- sd > 1e-10
    # QR roundoff in a structurally absent slope must not select a larger model.
    sd[!active] <- 0
    S[!active, ] <- S[, !active] <- 0
    R <- diag(ncol(basis))
    if (any(active)) R[active,active] <- stats::cov2cor(S[active,active,drop=FALSE])
    if (min(eigen(V[[j]], symmetric = TRUE, only.values = TRUE)$values) <= 1e-8 ||
        min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) <= 1e-8) {
      pilot_fit_error(sprintf("Singular covariance for %s.", name))
    }
    list(sd = unname(sd), R = R)
  }
  s <- transform_group(participant, design$Z_subj_cells)
  i <- transform_group(item, design$Z_item_cells)
  fitted_beta <- qr.solve(design$X_cells, mu)
  g <- build_calibrated_dgp(design, cell_probs = cell_probs,
    beta_input = if (is.null(cell_probs)) fitted_beta,
    chance = chance, subj_sd = s$sd, item_sd = i$sd,
    corr_structure = list(subj = s$R, item = i$R), trial_process = trial_process)
  original <- g
  original$beta <- fitted_beta
  g$source <- source
  g$pilot <- list(engine = if (inherits(fit, "glmerMod")) "lme4" else "glmmTMB",
    from = "fit", formula = deparse1(stats::formula(fit)),
    n_pairs = sum(!duplicated(mf[c(participant, item)])),
    n_subj = length(unique(mf[[participant]])), n_item = length(unique(mf[[item]])),
    n_trials = nrow(mf),
    fitted_probs = stats::setNames(dgp_cell_probabilities(original, "marginal"), design$cells$cell_name),
    replacement = if (!is.null(cell_probs)) g$target_cell_probs)
  g
}

#' @rdname dgp_from_fit
#' @export
#' @section Pilot arguments:
#' ```r
#' dgp_from(from = "pilot", data, design, response = "y",
#'   participant = "subj_id", item = "item_id", chance = 0, cell_probs = NULL,
#'   trial_process = NULL, source = NULL)
#' ```
dgp_from_pilot <- function(data, design, response = "y", participant = "subj_id",
                           item = "item_id", chance = 0, cell_probs = NULL,
                           trial_process = NULL, source = NULL) {
  check_parameter_source(source)
  if (!inherits(design, "glmmplanr_design") || design$has_testlet ||
      !rlang::is_string(participant) || !rlang::is_string(item) || participant == item) {
    cli::cli_abort("Supply a crossed design with distinct participant and item columns.")
  }
  tr <- prepare_observed_trials(data, design, response, participant, item, NULL)$trials
  check_pilot_cells(tr$cell_id, design)
  for (fn in design$factor_names) tr[[fn]] <- design$cells[[fn]][tr$cell_id]
  form <- stats::update(design$fixed_rhs, y ~ . + (1|subj_id) + (1|item_id))
  m <- lme4::glmer(form, data = tr, family = mafc_binomial(chance))
  g <- dgp_from_fit(m, design, "subj_id", "item_id", cell_probs, trial_process, source)
  g$pilot$from <- "pilot"
  g
}
