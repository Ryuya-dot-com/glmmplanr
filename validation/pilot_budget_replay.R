# Optional checks with fresh fits. The summary script needs no new simulations.
source("validation/pilot_budget.R")
args <- commandArgs(trailingOnly = TRUE)
folder <- if (length(args)) args[1] else "validation"
x <- readRDS(file.path(folder, "pilot_budget.rds"))$checks
# Count shared streams just once per eligible pilot and candidate.
grid <- expand.grid(j = 1:3, i = which(study$pilots$status == "ok"))
seeds <- with(grid, 763000L + 10L * i + j)
start <- function(k) glmmplanr:::allocate_stage_point_streams(k, 1L, 1L, 1L)[[1L]]
ref <- do.call(c, lapply(c(614814L,761012L,761013L), function(k)
  glmmplanr:::allocate_stage_point_streams(k, 1L, 1:2, 2L)))
sequences <- lapply(c(lapply(seeds, start), ref), function(first) {
  draw <- glmmplanr:::derive_rep_substreams
  v <- draw(first, 1024L)
  stopifnot(identical(v[1:64], draw(first, 64L)),
            identical(v[65:256], draw(first, 192L, 64L)),
            identical(v[257:1024], draw(first, 768L, 256L)))
  v
})
outer <- lapply(study$pilots$seed, function(k)
  glmmplanr:::with_rng_stream(k, .Random.seed, kind = "L'Ecuyer-CMRG"))
states <- c(outer, do.call(c, sequences))
stopifnot(length(states) == 712992L, !anyDuplicated(states))

# One archived screen per assumption and allocation, plus all three
# allocations from an eligible 72 x 24 pilot.
a <- prior[!duplicated(prior[c("key", "design")]), ]
third <- which(study$pilots$status == "ok" & study$pilots$group == 3)[1]
a <- rbind(a, prior[prior$i == third & prior$key == "base", ])
# Test both sides of the 1,024-attempt threshold for every allocation.
# Include partially observed screens closest to a possible reversal.
b <- subset(x, budget == 1024L)
b$margin <- ifelse(b$pass, b$hits - 845L, 844L - b$hits - (1024L - b$done))
b <- b[order(b$margin, b$i), ]
b <- b[!duplicated(b[c("design","pass")]), ]
stopifnot(nrow(a) == 27L, nrow(b) == 6L)
check <- function(j) {
  prefix <- j <= nrow(a)
  z <- if (prefix) a[j, ] else b[j - nrow(a), ]
  pilot <- study$pilots[z$i, ]
  target <- make_target(make_case(replay(pilot), pilot$effect, z$key))
  p <- match(z$design, ids)
  draws <- if (prefix) glmmplanr:::derive_rep_substreams(start(z$seed), 1024L)[1:64] else z$seed
  ev <- evaluate_design_point(target, candidates$n[p], candidates$m[p],
    nsim = if (prefix) 64L else 1024L, stream_seeds = draws)
  if (prefix) {
    stopifnot(ev$n_valid == z$valid, 64 * ev$power == z$hits,
              abs(ev$power_mc_lo - z$lower) < 1e-12)
  } else {
    hits <- round(1024 * ev$power)
    stopifnot(hits >= z$hits, hits - z$hits <= ev$n_valid - z$valid,
      ev$n_valid - z$valid <= 1024L - z$done,
      (ev$decision_status == "pass" && ev$valid_rate >= .9) == z$pass)
  }
  TRUE
}
ok <- parallel::mclapply(seq_len(nrow(a) + nrow(b)), check, mc.set.seed = FALSE,
  mc.cores = if (.Platform$OS.type == "windows") 1L else 6L)
stopifnot(all(vapply(ok, isTRUE, FALSE)))
print(b[c("i", "design", "key", "done", "hits", "pass")])
cat("Stream, prefix and full-budget checks passed.\n")
