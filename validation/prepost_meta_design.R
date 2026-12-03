# Run from the repository root with the matching package installed.
# Rscript validation/prepost_meta_design.R /path/to/checkpoints [workers] [homogeneous|heterogeneous|all]
library(glmmplanr)
stopifnot(requireNamespace("metafor", quietly = TRUE))
args <- commandArgs(TRUE)
stopifnot(length(args) >= 1L)
out <- args[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
out <- normalizePath(out, mustWork = TRUE)
workers <- if (length(args) > 1L) as.integer(args[2]) else 1L
phase <- if (length(args) > 2L) match.arg(args[3], c("homogeneous", "heterogeneous", "all")) else "all"
stopifnot(is.finite(workers), workers >= 1L)
cases <- expand.grid(k = c(6L, 12L), rho = c(0, .6), pre0_sd_pp = c(0, 6), block = 1:16)
cases$n_per_arm <- 288L %/% cases$k
cases$seed <- 831000L + seq_len(nrow(cases))
n_rep <- 64L
library_files <- c(system.file("R/glmmplanr.rdb", package = "glmmplanr"),
  list.files(system.file("libs", package = "glmmplanr"), pattern = "\\.(so|dll)$", recursive = TRUE, full.names = TRUE))
inputs <- list(cases = cases, nsim = n_rep, pre = .4, post0 = c(.30,.42), post1 = c(.80,.82),
  n_item = 20L, width_pp = 8, R = R.version.string, metafor = as.character(utils::packageVersion("metafor")),
  hashes = unname(tools::md5sum(c("validation/prepost_meta_design.R", library_files))))
manifest <- file.path(out, "inputs.rds")
if (file.exists(manifest)) stopifnot(identical(readRDS(manifest), inputs)) else {
  stopifnot(!length(list.files(out, "^block-")))
  saveRDS(inputs, manifest)
}
# The template's single fit is never recycled as a primary study.
templates <- lapply(c(0,.6), function(rho)
  evaluate_prepost_design(24, inputs$n_item, inputs$pre, inputs$post0, inputs$post1,
    pre_post_cor = rho, nsim = 1L, seed = 830000L))
path <- function(seed) file.path(out, sprintf("block-%d.rds", seed))
run <- function(i) {
  case <- cases[i, ]
  file <- path(case$seed)
  if (file.exists(file)) {
    prior <- readRDS(file)
    stopifnot(identical(prior$case, case), identical(prior$result$settings$nsim, n_rep))
    return(TRUE)
  }
  plan <- templates[[match(case$rho, c(0,.6))]]
  fit <- evaluate_prepost_meta_design(plan, data.frame(n_per_arm = rep(case$n_per_arm, case$k),
    n_item = inputs$n_item), pre0_sd_pp = case$pre0_sd_pp, width_pp = inputs$width_pp,
    nsim = n_rep, seed = case$seed)
  stopifnot(nrow(fit$replications) == 4L*n_rep, nrow(fit$study_fits) == 4L*n_rep*case$k)
  tmp <- tempfile(tmpdir = out)
  saveRDS(list(case = case, result = fit), tmp)
  stopifnot(file.rename(tmp, file))
  TRUE
}
selected <- switch(phase, homogeneous = which(cases$pre0_sd_pp == 0),
  heterogeneous = which(cases$pre0_sd_pp > 0), all = seq_len(nrow(cases)))
done <- if (.Platform$OS.type == "unix" && workers > 1L) {
  parallel::mclapply(selected, run, mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
} else lapply(selected, run)
stopifnot(all(vapply(done, isTRUE, logical(1))))
groups <- split(selected, interaction(cases[selected, c("k","rho","pre0_sd_pp")], drop = TRUE))
summaries <- lapply(groups, function(g) {
  batch <- lapply(path(cases$seed[g]), readRDS)
  rows <- do.call(rbind, lapply(batch, function(b) b$result$replications))
  first <- batch[[1L]]
  s <- glmmplanr:::prepost_meta_summary(rows, first$result$settings, first$case$k)
  stopifnot(all(s$nsim == 1024L))
  data.frame(first$case[c("k","n_per_arm","rho","pre0_sd_pp")], s, row.names = NULL)
})
destination <- if (phase == "all") "validation/prepost_meta_design.csv" else file.path(out, paste0(phase, ".csv"))
utils::write.csv(do.call(rbind, summaries), destination, row.names = FALSE)
