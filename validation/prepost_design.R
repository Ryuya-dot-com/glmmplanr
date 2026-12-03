# Run from the repository root with the matching package installed.
# Rscript validation/prepost_design.R [checkpoint directory] [workers]
library(glmmplanr)
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else tempfile("prepost-")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
workers <- if (length(args) > 1L) as.integer(args[2]) else 1L
cases <- expand.grid(n_per_arm = c(24L, 48L), pre_post_cor = c(0, .6),
  condition = c("null", "planned"), stringsAsFactors = FALSE)
cases$seed <- 731400L + seq_len(nrow(cases))
cases <- rbind(cases, data.frame(n_per_arm = 48L, pre_post_cor = .6,
  condition = "null_recheck", seed = 731901L))
n_rep <- 1024L
manifest <- file.path(out, "inputs.rds")
library_files <- c(system.file("R/glmmplanr.rdb", package = "glmmplanr"),
  list.files(system.file("libs", package = "glmmplanr"), pattern = "\\.(so|dll)$", recursive = TRUE, full.names = TRUE))
inputs <- list(cases = cases, nsim = n_rep, R = R.version.string,
  hashes = unname(tools::md5sum(c("validation/prepost_design.R", library_files))))
if (file.exists(manifest)) stopifnot(identical(readRDS(manifest), inputs)) else {
  stopifnot(!length(list.files(out, "^case-")))
  saveRDS(inputs, manifest)
}
run <- function(i) {
  case <- cases[i, ]
  file <- file.path(out, paste0("case-", case$seed, ".rds"))
  if (file.exists(file)) {
    prior <- readRDS(file)
    stopifnot(identical(prior$case, case), identical(prior$nsim, n_rep))
    return(prior$result)
  }
  alt <- case$condition == "planned"
  fit <- evaluate_prepost_design(case$n_per_arm, 20L, .4,
    c(.30, if (alt) .42 else .30), c(.80, if (alt) .82 else .80),
    pre_post_cor = case$pre_post_cor, nsim = n_rep, seed = case$seed)
  result <- data.frame(case, fit$summary, row.names = NULL)
  tmp <- tempfile(tmpdir = out)
  saveRDS(list(case = case, nsim = n_rep, result = result, fits = fit$replications), tmp)
  stopifnot(file.rename(tmp, file))
  result
}
rows <- if (.Platform$OS.type == "unix" && workers > 1L) {
  parallel::mclapply(seq_len(nrow(cases)), run, mc.cores = workers, mc.set.seed = FALSE)
} else lapply(seq_len(nrow(cases)), run)
stopifnot(all(vapply(rows, is.data.frame, logical(1))))
utils::write.csv(do.call(rbind, rows), "validation/prepost_design.csv", row.names = FALSE)
