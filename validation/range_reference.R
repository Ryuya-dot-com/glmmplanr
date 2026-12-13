# Independent GLMM reference bank for the three range searches.
library(glmmplanr)
inside <- function(name) getFromNamespace(name, "glmmplanr")
hashes <- inside(".glmmplanr_source_md5")
stopifnot(all(tools::md5sum(names(hashes)) == hashes))
inputs <- readRDS("validation/effect_range.rds")
base <- inputs$both$settings$spec$dgp
alloc <- data.frame(n_subj = c(120L,144L,96L,156L,192L), n_item = c(32L,32L,48L,32L,36L))
truth <- sort(unique(unlist(lapply(inputs, function(p) p$scenarios$truth_pp))))
specs <- lapply(scenario_dgps(base, "method", truth), function(g)
  specify_target(g, "method", "pp", alpha = .025, prob_se_method = "joint_delta"))
stopifnot(length(truth) == 17, max(abs(vapply(specs, "[[", 0, "true_prob_diff_pp") - truth)) < 1e-7)
cells <- expand.grid(id = seq_len(nrow(alloc)), j = seq_along(truth))
cells <- cbind(cells, alloc[cells$id, ], truth_pp = truth[cells$j])
cells$n <- with(cells, 4096L * (1L + (truth_pp %in% c(-1,1,5)) + 3L * (truth_pp == 4)))
blocks <- rep(seq_len(nrow(cells)), cells$n / 512L)
seed <- 10610000L
streams <- inside("allocate_stage_point_streams")(seed, 1L, seq_along(blocks), length(blocks))
meta <- list(seed = seed, cells = cells, blocks = blocks, hash = hashes,
  code = tools::md5sum(c("validation/range_reference.R","validation/effect_range.rds")),
  R = R.version.string, version = as.character(packageVersion("glmmplanr")))
stopifnot(sum(cells$n) == 471040, !anyDuplicated(vapply(streams, paste, "", collapse = ",")))
fit_block <- function(i) {
  a <- cells[blocks[i], ]
  ev <- inside("evaluate_design_point")(specs[[a$j]], a$n_subj, a$n_item, nsim = 512L,
    stream_seeds = inside("derive_rep_substreams")(streams[[i]], 512L), keep_estimates = TRUE)
  d <- attr(ev, "estimates")
  stopifnot(nrow(d) == 512, sum(d$valid) == ev$n_valid, !anyNA(d$valid))
  list(i = i, draws = d, singular = ev$singular_rate, coverage = ev$prob_coverage)
}
if (sys.nframe() == 0L) {
  path <- commandArgs(TRUE)[1]
  stopifnot(!is.na(path), dir.exists(path))
  files <- file.path(path, sprintf("block_%04d.rds",seq_along(blocks)))
  stamp <- file.path(path, "settings.rds")
  if (file.exists(stamp)) stopifnot(identical(readRDS(stamp), meta)) else saveRDS(meta, stamp)
  workers <- as.integer(Sys.getenv("RANGE_WORKERS", "1"))
  run_block <- function(i) {
    z <- fit_block(i)
    tmp <- paste0(files[i], ".partial")
    saveRDS(z, tmp)
    stopifnot(file.rename(tmp, files[i]))
    i
  }
  pending <- which(!file.exists(files))
  if (length(pending)) {
    done <- parallel::mclapply(pending, run_block, mc.cores = workers, mc.set.seed = FALSE)
    stopifnot(identical(unlist(done), pending))
  }
  results <- lapply(files, readRDS)
  stopifnot(identical(vapply(results, "[[", 0L, "i"), seq_along(blocks)))
  saveRDS(list(meta = meta, results = results), "validation/range_reference.rds")
  message("Reference fits: ", sum(cells$n), ", valid: ",
          sum(vapply(results, function(z) sum(z$draws$valid), 0)))
}
