# Run from the repository root with glmmplanr 0.1.3 installed.
# The smaller endorsement example defines a known population for this exercise.
# The validation runs never enter the pilot fits or the selection rule.
if (!"package:glmmplanr" %in% search()) library(glmmplanr)
# Keep package and numerical library versions without recording the host paths.
pilot_versions <- function(info = sessionInfo()) {
  for (field in c("BLAS", "LAPACK")) {
    if (!is.null(info[[field]])) info[[field]] <- basename(info[[field]])
  }
  for (group in c("otherPkgs", "loadedOnly")) {
    info[[group]] <- lapply(info[[group]], function(pkg) {
      attr(pkg, "file") <- NULL
      if (!is.null(pkg$Packaged)) pkg$Packaged <- sub(";.*", "", pkg$Packaged)
      pkg
    })
  }
  info
}

original <- readRDS("validation/allocation_evidence.rds")$smaller
settings <- attr(original, "validation_settings")
pop <- settings$spec
stopifnot(summary(original)$seed == 614814L, abs(pop$true_effect_target + 10) < 1e-8,
          pop$analysis_re == "maximal", pop$scale == "pp", pop$failure_policy == "effective")
pilots <- data.frame(n = c(24L, 72L, 72L), m = c(24L, 8L, 24L))
candidates <- data.frame(n = c(80L, 200L, 80L), m = c(48L, 48L, 120L))
ids <- paste(candidates$n, candidates$m, sep = "x")
n_outer <- 96L
n_inner <- 64L
# At 96 pilots, the largest binomial MCSE is 5.1 percentage points.
# The inner Wilson screen is deliberately coarse. It is part of the policy.
index <- expand.grid(rep = seq_len(n_outer), group = seq_len(nrow(pilots)))
index <- cbind(index, pilots[index$group, ], seed = 762000L + seq_len(nrow(index)))
rownames(index) <- NULL
make_target <- function(g) specify_target(g, "situ", "pp", engine = "bayes_laplace",
  analysis_re = "maximal", prob_se_method = "joint_delta", power_min = .8)
one <- function(i) {
  z <- index[i, ]
  set.seed(z$seed, "L'Ecuyer-CMRG", "Inversion", "Rejection")
  tr <- simulate_dgp_data(pop$dgp, n_subj = z$n, n_item = z$m)
  info <- data.frame(z, status = "ok", effect = NA_real_, subj_sd = NA_real_,
    slope_sd = NA_real_, item_sd = NA_real_, correlation = NA_real_,
    fitted = NA_character_, both = NA_character_, message = "")
  issues <- character()
  model <- tryCatch(withCallingHandlers(
    lme4::glmer(y ~ situ + (1 + situ | subj) + (1 | item), tr, family = binomial()),
    warning = function(w) {
      issues <<- c(issues, conditionMessage(w))
      invokeRestart("muffleWarning")
    }, message = function(m) {
      issues <<- c(issues, conditionMessage(m))
      invokeRestart("muffleMessage")
    }), error = identity)
  g <- if (inherits(model, "error")) model else
    tryCatch(dgp_from_fit(model, pop$dgp$design, "subj", "item"), error = identity)
  if (inherits(g, "error")) {
    info$status <- if (inherits(model, "error")) "fit_error" else if (lme4::isSingular(model))
      "singular" else "conversion_failed"
    info$message <- paste(c(issues, conditionMessage(g)), collapse = " ")
    return(list(info = info))
  }
  if (length(issues)) info$message <- paste(issues, collapse = " ")
  sp <- make_target(g)
  info$effect <- sp$true_effect_target
  info$subj_sd <- g$tau_subj[1]
  info$slope_sd <- g$tau_subj[2]
  info$item_sd <- g$tau_item[1]
  info$correlation <- g$R_subj[1,2]
  # The planning question prespecifies a negative self-minus-other effect.
  if (info$effect >= 0) {
    info$status <- "wrong_direction"
    return(list(info = info))
  }
  half <- make_target(scenario_dgps(g, "situ", effect_diffs_pp = info$effect / 2)[[1]])
  stopifnot(abs(half$true_effect_target - info$effect / 2) < 1e-7,
            isTRUE(all.equal(g$Sigma_subj, half$dgp$Sigma_subj)),
            isTRUE(all.equal(g$Sigma_item, half$dgp$Sigma_item)))
  screen <- function(target, j) {
    # Pair the two effect assumptions within a pilot and allocation.
    seed <- 763000L + 10L * i + j
    x <- evaluate_design_point(target, candidates$n[j], candidates$m[j],
                               nsim = n_inner, stream_seeds = seed)
    data.frame(i, design = ids[j], seed, effect = target$true_effect_target,
      valid = x$n_valid, hits = round(n_inner * x$power), lower = x$power_mc_lo,
      pass = x$decision_status == "pass" & x$valid_rate >= .90)
  }
  base <- smaller <- list()
  # Prefer the lower response burden. At equal burden prefer fewer items
  # per respondent. A second check is needed only if the first passed.
  for (j in seq_along(ids)) {
    base[[j]] <- screen(sp, j)
    if (base[[j]]$pass) {
      if (is.na(info$fitted)) info$fitted <- ids[j]
      smaller[[j]] <- screen(half, j)
      if (smaller[[j]]$pass) {
        info$both <- ids[j]
        break
      }
    }
  }
  list(info = info, base = do.call(rbind, base), smaller = do.call(rbind, smaller))
}
main_study <- function(j) validate_design_point(pop, candidates$n[j], candidates$m[j],
  nsim = 1024L, seed = 761010L + j, limits = settings$limits)
run_study <- function(cores = 4L) {
  path <- "validation/pilot_selection.rds"
  if (file.exists(path)) stop("Choose a fresh output path to preserve existing results.")
  jobs <- c(-2L, -3L, seq_len(nrow(index)))
  runs <- parallel::mclapply(jobs, function(i)
    tryCatch(if (i < 0) main_study(-i) else one(i), error = identity),
    mc.cores = if (.Platform$OS.type == "windows") 1L else cores, mc.set.seed = FALSE)
  bad <- vapply(runs, function(x) is.null(x) || inherits(x, c("error", "try-error")), FALSE)
  if (any(bad)) {
    saveRDS(runs, "validation/pilot_selection_incomplete.rds")
    stop("Failed jobs saved for diagnosis: ", paste(jobs[bad], collapse = ", "))
  }
  main <- setNames(c(list(original), runs[1:2]), ids)
  combine <- function(key) do.call(rbind, lapply(runs[-(1:2)], "[[", key))
  results <- list(pilots = combine("info"), fitted = combine("base"), half = combine("smaller"),
    candidates = candidates, inner = n_inner, validation = main, versions = pilot_versions())
  stopifnot(nrow(results$pilots) == nrow(index), identical(results$pilots$seed, index$seed))
  saveRDS(results, path)
  print(with(readRDS(path)$pilots, table(group, status)))
  print(do.call(rbind, lapply(main, summary)))
}
if (sys.nframe() == 0L) run_study()
