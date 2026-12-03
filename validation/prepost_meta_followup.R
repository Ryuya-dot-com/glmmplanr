# Two follow-ups selected after inspecting the original 1,024-replication grid.
# Rscript validation/prepost_meta_followup.R /path/to/checkpoints workers precision|null
library(glmmplanr)
stopifnot(requireNamespace("metafor", quietly = TRUE))
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
out <- args[1]
workers <- as.integer(args[2])
mode <- match.arg(args[3], c("precision", "null"))
stopifnot(is.finite(workers), workers >= 1L)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
studies <- data.frame(n_per_arm = rep(24L, 12), n_item = 20L)
if (mode == "null") {
  # Planned and null means both equal zero, with independent streams.
  cases <- data.frame(rho = 0, seed = 941000L + seq_len(32L))
  n_rep <- 64L
  spread <- 0
  post0 <- c(.30,.30)
  post1 <- c(.80,.80)
} else {
  cases <- expand.grid(rho = c(0, .6), block = seq_len(64L))
  cases$seed <- 951000L + seq_len(nrow(cases))
  n_rep <- 128L
  spread <- 6
  post0 <- c(.30,.42)
  post1 <- c(.80,.82)
}
rhos <- unique(cases$rho)
plans <- lapply(rhos, function(rho) evaluate_prepost_design(24, 20, .4, post0, post1,
  pre_post_cor = rho, nsim = 1))
path <- function(seed) file.path(out, sprintf("%s-%d.rds", mode, seed))
# Record the installed code and design used by each fresh run.
libs <- c(system.file("R/glmmplanr.rdb", package = "glmmplanr"),
  list.files(system.file("libs", package = "glmmplanr"), pattern = "\\.(so|dll)$", recursive = TRUE, full.names = TRUE))
manifest <- list(cases = cases, n_rep = n_rep, R = R.version.string,
  metafor = as.character(utils::packageVersion("metafor")), hashes = unname(tools::md5sum(c(libs,
    "validation/prepost_meta_followup.R"))))
manifest_path <- file.path(out, paste0(mode, "-inputs.rds"))
if (file.exists(manifest_path)) stopifnot(identical(readRDS(manifest_path), manifest)) else {
  stopifnot(!any(file.exists(path(cases$seed))))
  saveRDS(manifest, manifest_path)
}
run <- function(i) {
  file <- path(cases$seed[i])
  if (file.exists(file)) {
    x <- readRDS(file)
    stopifnot(identical(x$settings$seed, cases$seed[i]), identical(x$settings$nsim, n_rep))
  } else {
    p <- plans[[match(cases$rho[i], rhos)]]
    x <- evaluate_prepost_meta_design(p, studies, pre0_sd_pp = spread, nsim = n_rep, seed = cases$seed[i])
    tmp <- tempfile(tmpdir = out)
    saveRDS(x, tmp)
    stopifnot(file.rename(tmp, file))
  }
  a <- x$replications
  if (mode == "null") a$condition <- "null"
  a
}
rows <- if (.Platform$OS.type == "unix" && workers > 1L) {
  parallel::mclapply(seq_len(nrow(cases)), run, mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
} else lapply(seq_len(nrow(cases)), run)
stopifnot(all(vapply(rows, is.data.frame, logical(1))))
summary <- do.call(rbind, lapply(rhos, function(rho) {
  ix <- which(cases$rho == rho)
  s <- readRDS(path(cases$seed[ix[1]]))$settings
  a <- glmmplanr:::prepost_meta_summary(do.call(rbind, rows[ix]), s, nrow(studies))
  stopifnot(all(a$nsim == if (mode == "null") 4096L else 8192L))
  data.frame(k = 12L, n_per_arm = 24L, rho, pre0_sd_pp = spread, a)
}))
utils::write.csv(summary, paste0("validation/prepost_meta_", mode, "_recheck.csv"), row.names = FALSE)
