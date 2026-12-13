# Matched sensitivity study at 80 people x 120 items. Run from the package root.
library(glmmplanr)
reference <- readRDS("validation/pilot_confirmation.rds")
settings <- attr(reference, "validation_settings")
base <- settings$spec
g <- base$dgp
stopifnot(identical(summary(reference)$decision, "meets_limits"),
  identical(g$target_cell_probs, c(other = .55, self = .45)),
  base$criterion == "joint", base$ci_width == 15, base$power_min == .8,
  base$analysis_re == "maximal", base$engine == "bayes_laplace",
  base$prob_se_method == "joint_delta", base$failure_policy == "effective",
  base$scale == "pp", base$prob_estimand == "marginal", base$alpha == .05,
  identical(settings$limits, c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075)))
# Fixed budget. Pointwise 95% Wilson half-width about .0173 at .80, .0095 at .05.
n <- 2048L
seed <- 775301L
layouts <- c(4L, 20L, 40L, 60L)
shares <- c(0, .25)
conditions <- c("null", "planned")
truth <- c(null = 0, planned = -10)
streams <- setNames(lapply(glmmplanr:::allocate_stage_point_streams(seed, 1L, 1:2, 2L),
                            glmmplanr:::derive_rep_substreams, nsim = n), conditions)
stopifnot(!anyDuplicated(c(streams$null, streams$planned)))
material_sd <- unname(g$tau_item)
population <- list(null = glmmplanr:::null_target_spec(base), planned = base)

# Order all schedules by condition, then material and participant. The item
# identifiers may differ, but the same row always gets the same response.
prepare <- function(sp, count = 0L, share = 0) {
  d <- sp$dgp$design
  s <- generate_design_schedule(d, 80L, 120L)
  a <- s$trials
  a <- a[order(a$cell_id, a$item_id, a$subj_id), ]
  stopifnot(nrow(a) == 9600L, identical(a$subj_id, rep(1:80, 120)),
    identical(as.character(a$situ), rep(c("other", "self"), each = 4800)),
    all(table(a$subj_id, a$situ) == 60), all(table(a$subj_id, a$item_id) == 1),
    all(rowSums(table(a$item_id, a$situ) > 0) == 1),
    identical(d$X_cells, g$design$X_cells), identical(d$Z_subj_cells, g$design$Z_subj_cells),
    identical(d$Z_item_cells, g$design$Z_item_cells))
  if (count) {
    group <- match(a$testlet_id, unique(a$testlet_id))
    stopifnot(identical(group, rep(seq_len(count), each = 9600L / count)),
      all(colSums(table(group, a$situ) > 0) == count / 2L),
      all(d$Z_testlet_cells == 1), all(rowSums(table(a$item_id, group) > 0) == 1))
  }
  s$trials <- a
  list(spec = sp, trials = a, cache = glmmplanr:::prepare_cpp_schedule_cache(sp, s),
       situations = count, share = share)
}

layout <- function(count, share, condition) {
  d <- design_testlet(g$design$factors, testlet_size = 120L %/% count,
                      between_item = "situ", contrast = "treatment")
  model <- calibrate_dgp(d, population[[condition]]$dgp$target_cell_probs, subj_sd = g$tau_subj,
    item_sd = material_sd * sqrt(1 - share), corr_structure = g$corr_structure,
    control = calibrate_control(testlet_sd = material_sd * sqrt(share)))
  sp <- specify_target(model, "situ", "pp", criterion = "joint", ci_width = 15,
    analysis_re = "maximal", prob_se_method = "joint_delta", engine = "bayes_laplace")
  # Independently integrate the treatment-coded predictor, including covariance.
  S <- g$Sigma_subj
  v <- S[1,1] + c(0, S[2,2] + 2 * S[1,2]) + model$tau_item^2 + model$tau_testlet^2
  p <- mapply(function(mu, variance)
    integrate(function(z) plogis(mu + sqrt(variance) * z) * dnorm(z),
              -Inf, Inf, rel.tol = 1e-11)$value, model$mu_cells, v)
  stopifnot(abs(100 * diff(p) - truth[condition]) < 1e-7,
    max(abs(p - population[[condition]]$dgp$target_cell_probs)) < 1e-8,
    max(abs(model$Sigma_subj - S)) < 1e-12,
    abs(model$tau_item^2 + model$tau_testlet^2 - material_sd^2) < 1e-12,
    max(abs(model$mu_cells - population[[condition]]$dgp$mu_cells)) < 1e-7,
    abs(sp$true_effect_target - truth[condition]) < 1e-7,
    identical(sp$contrast_weights, base$contrast_weights))
  prepare(sp, count, share)
}

prepare_models <- function(condition) {
  nested <- lapply(shares, function(w) lapply(layouts, layout, share = w, condition = condition))
  list(independent = prepare(population[[condition]]), nested = do.call(c, nested))
}

fit_response <- function(y, model, audit) {
  fit <- glmmplanr:::fit_via_cpp_cached(list(y = y, nobs = length(y)), model$cache,
                                       model$spec, TRUE, "maximal", FALSE)
  if (audit) {
    tr <- model$trials
    tr$y <- y
    direct <- glmmplanr:::fit_single_dataset(tr, model$spec)
    fields <- c("status", "converged", "prob_est", "prob_se")
    stopifnot(isTRUE(all.equal(fit[fields], direct[fields], tolerance = 1e-8)))
  }
  valid <- glmmplanr:::valid_target_fit(fit$est, fit$se, fit$converged, fit$status,
                                        fit$prob_est, fit$prob_se, "pp")
  data.frame(valid, estimate = 100 * fit$prob_est, se = 100 * fit$prob_se,
             status = fit$status, reason = fit$error_reason)
}

one_study <- function(i, condition, models, audit = FALSE) {
  # Reuse draws across layouts and variance splits, never across conditions.
  draws <- glmmplanr:::with_rng_stream(streams[[condition]][[i]], {
    list(person = matrix(rnorm(160L), 80L) %*% chol(g$Sigma_subj),
         item = rnorm(120L), situation = matrix(rnorm(60L), 30L), u = runif(9600L))
  })
  person <- draws$person
  # Each half has 60 items, with all 80 people answering each item.
  eta <- rep(population[[condition]]$dgp$mu_cells, each = 4800L) +
    c(rep(person[,1], 60L), rep(person[,1] + person[,2], 60L))
  control <- NULL
  rows <- vector("list", length(models$nested))
  for (j in seq_along(rows)) {
    m <- models$nested[[j]]
    k <- m$situations
    b <- rep(draws$situation[seq_len(k / 2L), ], each = 120L / k)
    material <- material_sd * (sqrt(1 - m$share) * draws$item + sqrt(m$share) * b)
    y <- as.integer(draws$u < plogis(eta + rep(material, each = 80L)))
    if (m$share == 0 && !is.null(control)) {
      stopifnot(identical(y, control$y))
      omit <- control$fit
    } else {
      omit <- fit_response(y, models$independent, audit)
      if (m$share == 0) control <- list(y = y, fit = omit)
    }
    include <- fit_response(y, m, audit)
    rows[[j]] <- data.frame(condition, replication = i, share = m$share, situations = k,
      response = rlang::hash(y), other = sum(y[1:4800]), self = sum(y[4801:9600]),
      analysis = c("omit", "include"), rbind(omit, include))
  }
  do.call(rbind, rows)
}

run <- function(out, cores = 6L) {
  stopifnot(dir.exists(out), !file.exists(file.path(out, "pilot_situations.rds")))
  models <- lapply(conditions, prepare_models)
  jobs <- expand.grid(arm = 1:2, block = seq_len(n %/% 128L))
  chunk <- function(j) {
    condition <- conditions[jobs$arm[j]]
    ids <- (jobs$block[j] - 1L) * 128L + 1:128
    rows <- lapply(ids, one_study, condition = condition, models = models[[jobs$arm[j]]])
    result <- do.call(rbind, rows)
    cat(condition, "completed", min(ids), "to", max(ids), "\n")
    result
  }
  blocks <- parallel::mclapply(seq_len(nrow(jobs)), chunk, mc.set.seed = FALSE,
    mc.cores = if (.Platform$OS.type == "windows") 1L else cores, mc.preschedule = FALSE)
  stopifnot(all(vapply(blocks, is.data.frame, logical(1))))
  fits <- do.call(rbind, blocks)
  stopifnot(nrow(fits) == n * 32L)
  saveRDS(list(seed = seed, n = n, fits = fits, item_sd = material_sd, subject = g$Sigma_subj,
    probabilities = lapply(population, function(p) p$dgp$target_cell_probs),
    limits = settings$limits, version = packageVersion("glmmplanr"), R = R.version.string),
    file.path(out, "pilot_situations.rds"))
}
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  run(if (length(args)) args[1] else "validation")
}
