# Fixed-budget decisions on the original, paired pilot and allocation streams.
# Run from the package root with a fresh checkpoint directory.
source("validation/pilot_sensitivity.R")
previous <- readRDS("validation/pilot_sensitivity.rds")
stopifnot(identical(previous$rules$crossed, rules$crossed),
          identical(previous$choices[, "fitted"], study$pilots$fitted))
prior <- rbind(transform(study$fitted, key = "base"), transform(study$half, key = "half"),
               subset(previous$extra, key %in% rules$crossed))
stopifnot(!anyDuplicated(prior[c("i", "design", "key")]),
  all(prior$seed == 763000L + 10L * prior$i + match(prior$design, ids)),
  all(prior$valid == 64L), all(prior$pass == (prior$hits >= 58L)))
budgets <- c(64L, 256L, 1024L)
# Score test inversion for the two-sided 95% Wilson lower bound.
need <- ceiling(.8 * budgets + qnorm(.975) * sqrt(.8 * .2 * budgets))
valid_min <- ceiling(.90 * budgets)
stopifnot(all(need == c(58,218,845)))
# A conjunction can stop on any observed failure. Try the combined stress first.
stress <- c("half_joint", "half_item", "half_person", "half", "joint", "item", "person")
stopifnot(setequal(c("base", stress), rules$crossed))

run_pilot <- function(i) {
  z <- study$pilots[i, ]
  choices <- matrix(NA_character_, 2L, 3L,
                    dimnames = list(c("fitted", "crossed"), as.character(budgets)))
  choices[,1] <- previous$choices[i, rownames(choices)]
  if (z$status != "ok") return(list(choices = choices))
  g <- replay(z)
  old <- prior[prior$i == i, ]
  targets <- state <- checks <- list()
  streams <- lapply(seq_along(ids), function(j) {
    start <- glmmplanr:::allocate_stage_point_streams(763000L + 10L * i + j, 1L, 1L, 1L)[[1]]
    glmmplanr:::derive_rep_substreams(start, max(budgets))
  })
  screen <- function(key, j, b) {
    id <- paste(j, key)
    label <- paste(id, b)
    if (!is.null(checks[[label]])) return(checks[[label]]$pass)
    a <- state[[id]]
    if (is.null(a)) {
      hit <- old[old$design == ids[j] & old$key == key, ]
      a <- if (nrow(hit)) c(done = 64, hits = hit$hits, valid = hit$valid) else
        c(done = 0, hits = 0, valid = 0)
    }
    start <- a
    repeat {
      left <- budgets[b] - a[["done"]]
      pass <- a[["hits"]] >= need[b] && a[["valid"]] >= valid_min[b]
      if (pass || a[["hits"]] + left < need[b] || a[["valid"]] + left < valid_min[b]) break
      if (is.null(targets[[key]])) {
        sp <- make_target(make_case(g, z$effect, key))
        stopifnot(sp$failure_policy == "effective", sp$power_min == .8, sp$mc_conf_level == .95,
          abs(sp$true_effect_target - z$effect / if (startsWith(key, "half")) 2 else 1) < 1e-7)
        targets[[key]] <<- sp
      }
      size <- min(64L, left)
      draws <- streams[[j]][a[["done"]] + seq_len(size)]
      ev <- evaluate_design_point(targets[[key]], candidates$n[j], candidates$m[j],
                                  nsim = size, stream_seeds = draws)
      stopifnot(ev$nsim == size, !ev$curtailed)
      a <- a + c(size, round(size * ev$power), ev$n_valid)
    }
    state[[id]] <<- a
    checks[[label]] <<- data.frame(i, design = ids[j], key, budget = budgets[b],
      seed = 763000L + 10L * i + j, initial = start[["done"]], done = a[["done"]],
      hits = a[["hits"]], valid = a[["valid"]], pass)
    pass
  }
  for (b in 2:3) {
    for (j in seq_along(ids)) {
      if (is.na(choices["fitted", b])) {
        if (!screen("base", j, b)) next
        choices["fitted", b] <- ids[j]
      }
      for (key in c(stress, "base")) {
        ok <- screen(key, j, b)
        if (!ok) break
      }
      if (ok) {
        choices["crossed", b] <- ids[j]
        break
      }
    }
  }
  list(choices = choices, checks = do.call(rbind, checks))
}

run_budgets <- function(folder, cores = 10L) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path("validation", c("pilot_budget.R", "pilot_selection.R", "pilot_sensitivity.R",
    "pilot_selection.rds", "pilot_sensitivity.rds", "allocation_evidence.rds"))
  signature <- list(inputs = tools::md5sum(paths), R = R.version.string,
    package = packageVersion("glmmplanr"), lme4 = packageVersion("lme4"),
    library = unname(tools::md5sum(getLoadedDLLs()[["glmmplanr"]][["path"]])))
  file <- file.path(folder, "inputs.rds")
  if (file.exists(file)) stopifnot(identical(readRDS(file), signature)) else saveRDS(signature, file)
  worker <- function(i) {
    path <- file.path(folder, sprintf("pilot-%03d.rds", i))
    if (file.exists(path)) return(readRDS(path))
    result <- run_pilot(i)
    saveRDS(result, paste0(path, ".tmp"))
    stopifnot(file.rename(paste0(path, ".tmp"), path))
    result
  }
  # Start the pilots with long conjunctions first, so the last worker is not a bottleneck.
  jobs <- order(is.na(previous$choices[,"crossed"]), is.na(study$pilots$both), study$pilots$rep)
  ans <- parallel::mclapply(jobs, function(i) tryCatch(worker(i), error = identity),
    mc.cores = if (.Platform$OS.type == "windows") 1L else cores,
    mc.set.seed = FALSE, mc.preschedule = FALSE)
  bad <- vapply(ans, function(a) is.null(a) || inherits(a, c("error", "try-error")), FALSE)
  if (any(bad)) {
    print(ans[bad][[1]])
    stop("Failed pilots ", paste(jobs[bad], collapse = ", "))
  }
  ans <- ans[order(jobs)]
  result <- list(budgets = budgets, choices = simplify2array(lapply(ans, "[[", "choices")),
    checks = do.call(rbind, lapply(ans, "[[", "checks")), versions = pilot_versions(),
    inputs = signature$inputs)
  saveRDS(result, file.path(folder, "pilot_budget.rds"))
  print(apply(!is.na(result$choices), 1:2, sum))
}
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 1L)
  run_budgets(args[1])
}
