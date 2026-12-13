# Run from the package root after pilot_selection.R. Results are conditional
# on this population and menu. Only missing selection screens are simulated.
source("validation/pilot_selection.R")
study <- readRDS("validation/pilot_selection.rds")
stopifnot(identical(index, study$pilots[names(index)]),
          identical(study$candidates, candidates), study$inner == n_inner,
          identical(study$validation[[1]], original))

# Every rule keeps the original pilot screen. The two fixed values are
# information benchmarks for this generator, not independent prior evidence.
rules <- list(
  fitted = "base",
  both = c("base", "half"),
  item = c("base", "item"),
  person = c("base", "person"),
  variability = c("base", "item", "person", "joint"),
  half_item = c("base", "half", "item", "half_item"),
  half_person = c("base", "half", "person", "half_person"),
  crossed = c("base", "half", "item", "person", "joint", "half_item", "half_person", "half_joint"),
  reference_item = c("base", "reference"),
  fixed_effect = c("base", "fixed"),
  fixed_crossed = c("base", "fixed", "reference", "fixed_reference")
)

replay <- function(z) {
  set.seed(z$seed, "L'Ecuyer-CMRG", "Inversion", "Rejection")
  tr <- simulate_dgp_data(pop$dgp, n_subj = z$n, n_item = z$m)
  model <- lme4::glmer(y ~ situ + (1 + situ | subj) + (1 | item), tr, family = binomial())
  g <- dgp_from_fit(model, pop$dgp$design, "subj", "item")
  old <- c(z$effect, z$subj_sd, z$slope_sd, z$item_sd, z$correlation)
  new <- c(make_target(g)$true_effect_target, g$tau_subj, g$tau_item, g$R_subj[1, 2])
  stopifnot(max(abs(new - old)) < 1e-7)
  g
}

make_case <- function(g, effect, key) {
  if (startsWith(key, "half") || startsWith(key, "fixed")) {
    diff <- if (startsWith(key, "half")) effect / 2 else -10
    g <- scenario_dgps(g, "situ", effect_diffs_pp = diff)[[1]]
  }
  if (key %in% c("base", "half", "fixed")) return(g)
  person <- if (grepl("person|joint", key)) g$tau_subj * 1.25 else g$tau_subj
  item <- if (grepl("item|joint", key)) g$tau_item * 1.25 else g$tau_item
  if (endsWith(key, "reference")) item <- 1.0256
  calibrate_dgp(g$design, g$target_cell_probs, subj_sd = person, item_sd = item,
    corr_structure = g$corr_structure,
    control = calibrate_control(n_quad = g$n_quad, check_nsim = 1000L))
}

screen_pilot <- function(i) {
  z <- study$pilots[i, ]
  choices <- setNames(rep(NA_character_, length(rules)), names(rules))
  if (is.na(z$fitted)) return(list(choices = choices))
  g <- replay(z)
  targets <- cases <- extra <- list()
  screen <- function(key, j) {
    id <- paste(j, key)
    if (!is.null(extra[[id]])) return(extra[[id]]$pass)
    saved <- switch(key, base = study$fitted, half = study$half)
    if (!is.null(saved)) {
      hit <- which(saved$i == i & saved$design == ids[j])
      if (length(hit)) return(saved$pass[hit])
    }
    if (is.null(targets[[key]])) {
      h <- make_case(g, z$effect, key)
      targets[[key]] <<- make_target(h)
      cases[[key]] <<- data.frame(i, key, other = h$target_cell_probs[1],
        self = h$target_cell_probs[2], eta_other = h$mu_cells[1], eta_self = h$mu_cells[2],
        subj_sd = h$tau_subj[1], slope_sd = h$tau_subj[2], item_sd = h$tau_item[1],
        rho = h$R_subj[1, 2], row.names = NULL)
    }
    seed <- 763000L + 10L * i + j
    sp <- targets[[key]]
    x <- evaluate_design_point(sp, candidates$n[j], candidates$m[j],
                               nsim = n_inner, stream_seeds = seed)
    stopifnot(x$nsim == n_inner, !x$curtailed)
    extra[[id]] <<- data.frame(i, design = ids[j], key, seed, effect = sp$true_effect_target,
      valid = x$n_valid, hits = round(n_inner * x$power), lower = x$power_mc_lo,
      pass = x$decision_status == "pass" & x$valid_rate >= .90)
    extra[[id]]$pass
  }
  # Stop a conjunction at its first failure. Never treat skipped cells as failures.
  for (j in seq_along(ids)) {
    for (rule in names(choices)[is.na(choices)]) {
      for (key in rules[[rule]]) {
        passed <- screen(key, j)
        if (!passed) break
      }
      if (passed) choices[rule] <- ids[j]
    }
  }
  stopifnot(identical(choices[["fitted"]], z$fitted), identical(choices[["both"]], z$both))
  list(choices = choices, cases = do.call(rbind, cases), extra = do.call(rbind, extra))
}

# A separate planned-effect sample supplies the missing width information.
# The illustrative 15 pp full width does not influence allocation selection.
precision <- function(j) {
  sp <- specify_target(pop$dgp, "situ", "pp", criterion = "joint", ci_width = 15,
    power_min = .8, engine = "bayes_laplace", analysis_re = "maximal",
    prob_se_method = "joint_delta")
  seed <- 774300L + j
  x <- evaluate_design_point(sp, candidates$n[j], candidates$m[j],
    nsim = 1024L, stream_seeds = seed)
  data.frame(design = ids[j], seed, width_limit_pp = sp$ci_width, x)
}

run_sensitivity <- function(directory, cores = 6L) {
  path <- "validation/pilot_sensitivity.rds"
  if (file.exists(path)) stop("Preserve the existing results and use a fresh checkout.")
  dir.create(directory, showWarnings = FALSE, recursive = TRUE)
  jobs <- c(-seq_along(ids), order(study$pilots$group != 2L, study$pilots$rep))
  # Use a fresh directory for each study. Interrupted runs can resume there.
  worker <- function(i) {
    file <- file.path(directory, paste0("job", i, ".rds"))
    if (file.exists(file)) return(readRDS(file))
    result <- if (i < 0L) precision(-i) else screen_pilot(i)
    saveRDS(result, paste0(file, ".tmp"))
    stopifnot(file.rename(paste0(file, ".tmp"), file))
    result
  }
  runs <- parallel::mclapply(jobs, function(i) tryCatch(worker(i), error = identity),
    mc.cores = if (.Platform$OS.type == "windows") 1L else cores,
    mc.preschedule = FALSE, mc.set.seed = FALSE)
  bad <- vapply(runs, function(x) is.null(x) || inherits(x, c("error", "try-error")), FALSE)
  if (any(bad)) {
    print(runs[bad][[1]])
    stop("Failed jobs: ", paste(jobs[bad], collapse = ", "))
  }
  work <- runs[match(seq_len(nrow(index)), jobs)]
  combine <- function(key) do.call(rbind, lapply(work, "[[", key))
  result <- list(rules = rules, choices = combine("choices"), cases = combine("cases"),
    extra = combine("extra"), width = do.call(rbind, runs[jobs < 0L]), versions = pilot_versions())
  saveRDS(result, path)
  print(colSums(!is.na(result$choices)))
  print(table(result$extra$key))
}
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  run_sensitivity(if (length(args)) args[1] else tempfile("pilot-"))
}
