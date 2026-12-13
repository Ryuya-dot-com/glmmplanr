# Run from the source root with this checkout installed in the active R library.
# Arguments: output directory, worker count, optional checkpoint directory.
library(glmmplanr)
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else "validation/observed_influence"
workers <- if (length(args) >= 2L) as.integer(args[2L]) else 1L
cache <- if (length(args) >= 3L) args[3L] else tempfile("influence-batches-")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
stopifnot(workers >= 1L, packageVersion("glmmplanr") == "0.1.3",
          is.function(getS3method("confint", "glmmplanr_influence")))

scenario <- function(id, people = 16L, items = 8L, p0 = .48, p1 = .52,
                     allocation = "latin_square", presented = NA_integer_, missing = 0,
                     dropout = 0, chance = 0, altered = "none") {
  data.frame(id, people, items, allocation, presented, missing, dropout,
             p0, p1, chance, altered)
}
cases <- do.call(rbind, list(
  scenario("balanced"), scenario("null", p0 = .5, p1 = .5),
  scenario("four_people", people = 4L), scenario("four_items", items = 4L),
  scenario("four_between_people", people = 4L, allocation = "between_subj"),
  scenario("four_between_items", items = 4L, allocation = "between_item"),
  scenario("one_person_per_arm", people = 2L, allocation = "between_subj"),
  scenario("one_item_per_arm", items = 2L, allocation = "between_item"),
  scenario("sparse", presented = 4L, missing = .35, dropout = .15),
  scenario("floor", p0 = .02, p1 = .06), scenario("ceiling", p0 = .94, p1 = .98),
  scenario("guessing_floor", p0 = .35, p1 = .39, chance = 1/3),
  scenario("altered_person", altered = "participant"), scenario("altered_item", altered = "item")
))
engines <- c("bayes_laplace", "cpp_laplace")
n_rep <- 1024L
streams <- glmmplanr:::make_lecuyer_streams(20261210L, n_rep)
prepare <- function(s) {
  design <- design_crossed(list(arm = c("A", "B")), allocation = s$allocation,
    items_per_subject = if (!is.na(s$presented)) s$presented,
    item_seed = 37L, attrition = s$missing, participant_dropout = s$dropout)
  dgp <- calibrate_dgp(design, c(A = s$p0, B = s$p1), chance = s$chance,
                      subj_sd = .7, item_sd = .7, slope_sd_ratio = 0)
  specs <- lapply(engines, function(engine) specify_target(dgp, "arm", scale = "pp",
    engine = engine, analysis_re = "intercept_only"))
  stopifnot(abs(specs[[1]]$true_prob_diff_pp - 100 * (s$p1 - s$p0)) < 1e-6)
  list(dgp = dgp, schedule = generate_design_schedule(design, s$people, s$items), specs = specs)
}
settings <- lapply(seq_len(nrow(cases)), function(i) prepare(cases[i, ]))

run_case <- function(i, rep_id) {
  s <- cases[i, ]
  cfg <- settings[[i]]
  dat <- glmmplanr:::with_rng_stream(streams[[rep_id]], {
    trials <- simulate_dgp_data(cfg$dgp, schedule = cfg$schedule)
    list(trials = trials, person = sample.int(s$people, 1L), item = sample.int(s$items, 1L))
  })
  tr <- dat$trials
  tr$subj_id <- factor(tr$subj_id, levels = seq_len(s$people))
  tr$item_id <- factor(tr$item_id, levels = seq_len(s$items))
  changed <- 0L
  if (s$altered != "none") {
    selected <- if (s$altered == "participant") tr$subj_id == dat$person else tr$item_id == dat$item
    replacement <- as.integer(tr$arm[selected] == "A")
    changed <- sum(tr$y[selected] != replacement)
    tr$y[selected] <- replacement
  }
  do.call(rbind, lapply(cfg$specs, function(sp) {
    fit <- check_influence(sp, tr)
    sm <- summary(fit)
    d <- fit$deletions
    b <- sm$by_unit
    good <- is.finite(fit$full$estimate) && is.finite(fit$full$std_error) && fit$full$std_error > 0
    ci <- if (good) as.numeric(confint(fit, type = "target")) else rep(NA_real_, 2L)
    target_id <- ifelse(b$unit == "participant", dat$person, dat$item)
    idx <- match(paste(b$unit, target_id), paste(d$unit, d$id))
    stopifnot(!anyNA(idx), identical(b$unit, c("participant", "item")),
              all(b$n_attempted + b$n_unobserved == c(s$people, s$items)))
    data.frame(id = s$id, rep_id, engine = sp$engine, unit = b$unit, n_used = fit$full$n_used,
      full_status = fit$full$status, full_singular = fit$full$singular, estimate = fit$full$estimate,
      se = fit$full$std_error, lower = ci[1], upper = ci[2], changed,
      attempted = b$n_attempted, estimated = b$n_estimated, failed = b$n_failed,
      unobserved = b$n_unobserved, reversed = b$n_reversed, max_shift = b$max_abs_change,
      separation = vapply(b$unit, function(u) sum(d$unit == u & d$status == "separation"), integer(1)),
      no_support = vapply(b$unit, function(u) sum(d$unit == u & d$status == "insufficient_data"), integer(1)),
      nominated_id = target_id, nominated_estimate = d$estimate[idx], nominated_change = d$change[idx],
      nominated_top = is.finite(d$change[idx]) & b$max_abs_change > 0 & abs(d$change[idx]) == b$max_abs_change)
  }))
}

# Failures interrupt aggregation. Completed batches survive interruptions.
stamp <- list(version = as.character(packageVersion("glmmplanr")), R = R.version.string,
  installed = tools::md5sum(list.files(system.file(package = "glmmplanr"),
    pattern = "(\\.rdb|\\.so|\\.dll)$", recursive = TRUE, full.names = TRUE)),
  script = unname(tools::md5sum("validation/observed_influence.R")))
stamp_path <- file.path(cache, "source.rds")
if (file.exists(stamp_path)) stopifnot(identical(readRDS(stamp_path), stamp)) else saveRDS(stamp, stamp_path)
batches <- split(seq_len(n_rep), ceiling(seq_len(n_rep) / 16L))
run_batch <- function(j) {
  path <- file.path(cache, sprintf("batch-%03d.rds", j))
  if (!file.exists(path)) {
    values <- lapply(batches[[j]], function(r) {
      do.call(rbind, lapply(seq_len(nrow(cases)), run_case, rep_id = r))
    })
    saveRDS(do.call(rbind, values), paste0(path, ".tmp"))
    stopifnot(file.rename(paste0(path, ".tmp"), path))
  }
  path
}
paths <- if (workers == 1L) lapply(seq_along(batches), run_batch) else
  parallel::mclapply(seq_along(batches), run_batch, mc.cores = workers, mc.preschedule = FALSE)
stopifnot(all(vapply(paths, function(x) is.character(x) && length(x) == 1L && file.exists(x), logical(1))))
rows <- do.call(rbind, lapply(unlist(paths), readRDS))
stopifnot(nrow(rows) == nrow(cases) * n_rep * length(engines) * 2L,
          !anyDuplicated(rows[c("id", "rep_id", "engine", "unit")]),
          all(rows$estimated + rows$failed == rows$attempted))
write.csv(cases, file.path(out, "scenarios.csv"), row.names = FALSE)
con <- gzfile(file.path(out, "replications.csv.gz"), "wt")
write.csv(rows, con, row.names = FALSE)
close(con)

rate <- function(x, label) {
  n <- sum(!is.na(x))
  k <- sum(x, na.rm = TRUE)
  ci <- glmmplanr:::wilson_mc_ci(k, n)
  setNames(c(k, n, if (n) k/n else NA_real_, unname(ci)),
           paste(label, c("count", "denom", "rate", "lo", "hi"), sep = "_"))
}
summary_rows <- lapply(split(rows, list(rows$id, rows$engine, rows$unit), drop = TRUE), function(a) {
  s <- cases[match(a$id[1L], cases$id), ]
  truth <- if (s$altered == "none") 100 * (s$p1 - s$p0) else NA_real_
  valid <- is.finite(a$lower) & is.finite(a$upper)
  covered <- a$lower <= truth & a$upper >= truth
  shift <- a$max_shift[is.finite(a$max_shift)]
  comparable <- is.finite(a$nominated_change)
  top <- ifelse(comparable, a$nominated_top, NA)
  metadata <- data.frame(id = s$id, engine = a$engine[1], unit = a$unit[1], truth,
    mean_n_used = mean(a$n_used), attempted = sum(a$attempted), failures = sum(a$failed),
    separation = sum(a$separation), no_support = sum(a$no_support), unobserved = sum(a$unobserved),
    bias = if (any(valid)) mean(a$estimate[valid] - truth) else NA_real_,
    median_max_shift = if (length(shift)) median(shift) else NA_real_,
    q90_max_shift = if (length(shift)) unname(quantile(shift, .90)) else NA_real_)
  cbind(metadata, as.data.frame(as.list(c(rate(valid, "interval"), rate(covered, "coverage"),
    rate(if (is.na(truth)) rep(NA, nrow(a)) else valid & covered, "covered_all"),
    rate(a$reversed > 0, "reversal"), rate(a$failed > 0, "any_failure"),
    rate(top, "nominated_top")))))
})
write.csv(do.call(rbind, summary_rows), file.path(out, "summary.csv"), row.names = FALSE)
