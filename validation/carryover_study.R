# Run from the package root with the matching build installed. See validation/README.md.
library(glmmplanr)
methods <- c("restudy", "retrieval")
models <- c("omit", "one_way", "two_way")
ref <- parameter_reference("3afc")
cases <- data.frame(id = 1:15, people = c(36L,48L,64L), words = c(32L,24L,18L),
  history = rep(c("none","BA","AB","break","skip"), each = 3L))

setup <- function(id) {
  p <- cases[id, ]
  d <- design_crossed(list(method = methods), transition_balance = TRUE,
    order_seed = 1L, block_size = if (p$history == "break") p$words %/% 2L)
  h <- matrix(0, 2, 2, dimnames = list(methods, methods))
  if (p$history == "AB") h[1,2] <- .4
  if (p$history %in% c("BA","break","skip")) h[2,1] <- .4
  g <- calibrate_dgp(d, c(.60,.70), ref$chance, ref$subj_sd, ref$item_sd, corr_structure = 0,
    trial_process = trial_process(carryover = h, reset_by_block = p$history == "break"))
  sp <- specify_target(g, "method", "logit", prob_se_method = "joint_delta")
  stopifnot(abs(g$chance - 1/3) < 1e-14, all(g$Sigma_subj[-1] == 0), all(g$Sigma_item[-1] == 0),
            sp$analysis_re == "intercept_only", sp$analysis_link == "match_dgp")
  list(p = p, d = d, sp = sp)
}

# The scheduled trial is never seen if skipped. Only presented trials can be predecessors.
sample_study <- function(cfg, seed, beta, verify = FALSE) {
  p <- cfg$p
  d <- cfg$d
  d$order_seed <- seed + 10000000L
  s <- generate_design_schedule(d, p$people, p$words)
  t <- s$trials
  stopifnot(nrow(t) == 1152L, all(t$trial_position == rep(seq_len(p$words), p$people)))
  if (verify) stopifnot(all(check_order(s)$transitions == p$people * (p$words - 1)/4),
                        all(check_order(s)$position == p$people/2))
  set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  if (p$history == "skip") {
    t <- t[runif(nrow(t)) >= .10, ]
    t$trial_position <- sequence(tabulate(t$subj_id, p$people))
  }
  # Calculate the two exposures from the presentation log, without access to the simulated shifts.
  n <- nrow(t)
  start <- c(TRUE, diff(t$subj_id) != 0 | diff(t$block_id) != 0)
  B <- t$method == "retrieval"
  prev <- c(FALSE, B[-n])
  BA <- as.integer(!start & prev & !B)
  AB <- as.integer(!start & !prev & B)
  x <- cbind(intercept = 1, method = B - .5, BA, AB)
  stopifnot(qr(x)$rank == 4L, all(tabulate(t$subj_id,p$people) > 0),
            all(tabulate(t$item_id,p$words) > 0))
  base <- glmmplanr:::prepare_cpp_schedule_cache(cfg$sp,
    list(trials = t, n_subj = p$people, n_item = p$words))
  shift <- switch(p$history, none = rep(0,n), AB = .4 * AB, .4 * BA)
  stopifnot(base$eff_idx == 2L, all(base$X_full == x[,1:2]), all(base$adjustments$shift == shift))
  base$mu_trial <- as.numeric(cfg$sp$dgp$beta[1]) + beta * x[,2]
  if (beta != 0) stopifnot(max(abs(base$mu_trial - cfg$sp$dgp$mu_cells[t$cell_id])) < 1e-9)
  y <- glmmplanr:::simulate_fast_y_keep(base)$y
  stopifnot(length(y) == n)
  if (verify) {
    # Alternative calculation using the original trial IDs and independent group boundaries.
    blocks <- split(B, interaction(t$subj_id,t$block_id))
    changes <- unlist(lapply(blocks, diff), use.names = FALSE)
    stopifnot(sum(BA) == sum(changes == -1), sum(AB) == sum(changes == 1),
              sum(start) == length(blocks))
    set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
    if (p$history == "skip") stopifnot(all(which(runif(1152) >= .10) == t$trial_id))
    u <- rnorm(2L*p$people)[seq_len(p$people)] * ref$subj_sd
    v <- rnorm(2L*p$words)[seq_len(p$words)] * ref$item_sd
    eta <- cfg$sp$dgp$beta[1] + beta*(B-.5) + u[t$subj_id] + v[t$item_id] + shift
    stopifnot(all(y == rbinom(n,1,(1 + 2*plogis(eta))/3)))
  }
  list(x = x, y = y, sid = t$subj_id, iid = t$item_id, starts = sum(start))
}

fit_study <- function(z, cfg, j) {
  x <- z$x[,seq_len(j+1L)]
  Z <- matrix(1, nrow(x), 1L)
  f <- glmmplanr:::run_cpp_glmm_core(z$y, x, z$sid - 1L, Z, cfg$p$people,
    z$iid - 1L, Z, cfg$p$words, integer(), matrix(0,nrow(x),0L), 0L,
    ref$chance, 0L, TRUE, cfg$sp, FALSE, 2L)
  if (!isTRUE(f$converged)) return(list(est = NA_real_, se = NA_real_, status = f$status))
  list(est = f$est, se = f$se, status = "converged")
}

run_arm <- function(a, n, verify = FALSE) {
  cfg <- setup(a$id)
  beta <- if (a$planned) cfg$sp$true_beta else 0
  seeds <- a$first_seed + seq_len(n) - 1L
  vals <- array(NA_real_, c(2L,3L,n), list(c("est","se"),models,NULL))
  status <- matrix("", n, 3L, dimnames = list(NULL, models))
  counts <- matrix(0L, n, 5L, dimnames = list(NULL, c("shown","starts","BA","AB","y_check")))
  for (i in seq_len(n)) {
    z <- sample_study(cfg, seeds[i], beta, verify || i == 1L)
    counts[i,] <- c(length(z$y), z$starts, sum(z$x[,3]), sum(z$x[,4]), sum(seq_along(z$y)*z$y))
    for (j in 1:3) {
      f <- fit_study(z,cfg,j)
      vals[,j,i] <- c(f$est, f$se)
      status[i,j] <- f$status
    }
  }
  list(arm = a, beta = beta, estimates = vals, status = status, counts = counts)
}

simulate_cases <- function(phase, path) {
  n <- switch(phase, pilot = 4L, screen = 2048L, confirm = 4096L, reset = 4096L)
  ids <- cases$id
  if (phase == "confirm") {
    screen <- read.csv(file.path(path,"carryover_screen.csv"))
    stopifnot(nrow(screen) == 45L, all(screen$n == 2048L))
    # Reference size, both carryover directions, plus any unresolved decision.
    ids <- sort(unique(c(5L,8L,screen$id[screen$decision == "uncertain"])))
  }
  # Added after screening. The three apparent two-way passes cleared 80% by <1 point.
  if (phase == "reset") ids <- 10:12
  a <- expand.grid(id = ids, planned = c(FALSE, TRUE))
  a$first_seed <- switch(phase, pilot = 3100000L, screen = 4100000L, confirm = 5100000L, reset = 6100000L) +
    10000L * a$id + 5000L * a$planned + 1L
  runs <- parallel::mclapply(seq_len(nrow(a)), function(i) {
    cat(phase, "case", a$id[i], if (a$planned[i]) "planned" else "null", "\n")
    run_arm(a[i,], n, phase == "pilot")
  }, mc.cores = if (.Platform$OS.type == "windows") 1L else 4L, mc.set.seed = FALSE)
  for (r in runs) if (inherits(r, "try-error")) stop(as.character(r))
  stopifnot(all(vapply(runs, function(r) is.list(r) && nrow(r$status) == n, TRUE)))
  study <- list(cases = cases[ids,], n = n, phase = phase, ref = ref, runs = runs)
  saveRDS(study, file.path(path,paste0("carryover_",phase,".rds")))
  print(table(unlist(lapply(runs, function(r) r$status))))
}
if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args) == 2L, args[1] %in% c("pilot","screen","confirm","reset"), dir.exists(args[2]))
  print(system.time(simulate_cases(args[1],args[2])))
}
