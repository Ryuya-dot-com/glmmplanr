# Full public API searches held out from the GLMM reference bank.
source("validation/range_reference.R")
path <- commandArgs(TRUE)[1]
stopifnot(!is.na(path), dir.exists(path))
workers <- as.integer(Sys.getenv("RANGE_WORKERS","1"))
runs <- expand.grid(run=1:2, goal=names(inputs), stringsAsFactors=FALSE)
runs$seed <- 10620000L + seq_len(nrow(runs))
settings <- list(meta = meta, runs = runs, code = tools::md5sum("validation/range_replay.R"))
stamp <- file.path(path, "replay.rds")
if (file.exists(stamp)) stopifnot(identical(readRDS(stamp),settings)) else saveRDS(settings,stamp)
results <- lapply(seq_len(nrow(runs)), function(i) {
  a <- runs[i, ]
  f <- file.path(path, paste0("run",i,".rds"))
  if (file.exists(f)) return(readRDS(f))
  message(Sys.time(), " ", a$goal, " run ", a$run)
  s <- inputs[[a$goal]]$settings
  p <- plan_effect_range(base, "method", s$effect_range_pp, alloc, a$goal, s$margin_pp,
    n_points = 3L, alpha=.025, equivalence_alpha=.025, power_min=.80, max_error=.05,
    min_valid_rate=.99, nsim=128, nsim_verify=2048, seed=a$seed, workers=workers,
    parallel_backend = if (.Platform$OS.type == "unix") "multicore" else "auto")
  stopifnot(identical(p$scenarios, inputs[[a$goal]]$scenarios))
  print(summary(p))
  saveRDS(p, paste0(f,".partial"))
  stopifnot(file.rename(paste0(f,".partial"),f))
  p
})
saveRDS(list(settings=settings,results=results),"validation/range_replay.rds")
