# Rscript --vanilla validation/carryover_results.R screen|confirm [input] [output]
source("validation/carryover_study.R")

limits <- c(fpr = .075, power = .80, coverage = .925)
rate <- function(x) {
  k <- sum(x)
  n <- length(x)
  stopifnot(n > 0L)
  ci <- glmmplanr:::wilson_mc_ci(k,n)
  if (min(k,n-k) >= 5L)
    stopifnot(max(abs(ci - prop.test(k,n,correct = FALSE)$conf.int)) < 1e-10)
  c(estimate = k/n, ci)
}

score <- function(h0, h1, target) {
  ok <- function(b) is.finite(b[1,]) & is.finite(b[2,]) & b[2,] > 0
  detect <- function(b) ok(b) & 2*pnorm(-abs(b[1,]/b[2,])) < .05
  valid <- ok(h1)
  fp <- detect(h0)
  power <- detect(h1)
  cover <- abs(h1[1,valid] - target) <= qnorm(.975)*h1[2,valid]
  F <- rate(fp)
  P <- rate(power)
  C <- rate(cover)
  outcome <- function(bound, other, limit) {
    if (bound >= limit) "pass" else if (other < limit) "fail" else "uncertain"
  }
  tests <- c(valid = if (min(mean(ok(h0)),mean(valid)) >= .90) "pass" else "fail",
             fpr = outcome(-F[3],-F[2],-limits["fpr"]),
             power = outcome(P[2],P[3],limits["power"]),
             coverage = outcome(C[2],C[3],limits["coverage"]))
  decision <- if (any(tests == "fail")) "fail" else if (all(tests == "pass")) "pass" else "uncertain"
  data.frame(n = length(fp), valid_null = sum(ok(h0)), valid_planned = sum(valid),
    null_hits = sum(fp), planned_hits = sum(power), covered = sum(cover),
    fpr = F[1], fpr_lo = F[2], fpr_hi = F[3], power = P[1], power_lo = P[2], power_hi = P[3],
    coverage = C[1], coverage_lo = C[2], coverage_hi = C[3],
    null_bias = mean(h0[1,ok(h0)]), planned_bias = mean(h1[1,valid]) - target, decision,
    fail = paste(names(tests)[tests == "fail"], collapse = "+"),
    uncertain = paste(names(tests)[tests == "uncertain"], collapse = "+"), row.names = NULL)
}

recount <- function(phase, path, out) {
  x <- readRDS(file.path(path,paste0("carryover_",phase,".rds")))
  n <- x$n
  m <- nrow(x$cases)
  stopifnot(x$phase == phase, identical(x$ref, ref), length(x$runs) == 2L*m,
            identical(x$cases,cases[x$cases$id,]), n == switch(phase,pilot=4L,screen=2048L,confirm=4096L,reset=4096L))
  if (phase %in% c("pilot","screen")) stopifnot(m == 15L)
  if (phase == "confirm") {
    screen <- read.csv(file.path(path,"carryover_screen.csv"))
    stopifnot(identical(x$cases$id,sort(unique(c(5L,8L,screen$id[screen$decision=="uncertain"])))))
  }
  if (phase == "reset") stopifnot(identical(x$cases$id,10:12))
  seeds <- unlist(lapply(x$runs, function(r) r$arm$first_seed + seq_len(n) - 1L))
  offset <- switch(phase,pilot=3100000L,screen=4100000L,confirm=5100000L,reset=6100000L)
  first <- offset + 10000L * rep(x$cases$id,2L) + rep(c(1L,5001L),each=m)
  stopifnot(!anyDuplicated(c(seeds,seeds + 10000000L)), all(seeds[seq(1,length(seeds),by=n)] == first))
  rows <- lapply(seq_len(m), function(i) {
    p <- x$cases[i,]
    cfg <- setup(p$id)
    a <- x$runs[[i]]
    b <- x$runs[[i+m]]
    stopifnot(!a$arm$planned, b$arm$planned, a$beta == 0, b$beta == cfg$sp$true_beta)
    for (r in list(a,b)) {
      s <- r$counts
      valid <- r$status == "converged"
      stopifnot(r$arm$id == p$id, nrow(s) == n, identical(colnames(r$status),models),
        identical(dim(r$estimates),c(2L,3L,n)), all(s[,"starts"] == p$people*(1+(p$history == "break"))),
        all(is.finite(r$estimates[1,,]) == t(valid)), all(is.finite(r$estimates[2,,]) == t(valid)),
        all(r$estimates[2,,][t(valid)] > 0), all(s[,"shown"] <= 1152L))
      if (p$history != "skip") stopifnot(all(s[,"shown"] == 1152L))
      if (p$id <= 9L) stopifnot(all(s[,c("BA","AB")] == p$people*(p$words-1)/4))
      # Replay both ends of each independent stream, including actual trial removal.
      for (k in c(1L,n)) {
        z <- sample_study(cfg,r$arm$first_seed + k - 1L,r$beta,TRUE)
        stopifnot(all(s[k,] == c(length(z$y),z$starts,sum(z$x[,3]),sum(z$x[,4]),sum(seq_along(z$y)*z$y))))
        for (j in 1:3) {
          f <- fit_study(z,cfg,j)
          stopifnot(r$status[k,j] == f$status,
            isTRUE(all.equal(unname(r$estimates[,j,k]),c(f$est,f$se),tolerance=1e-9)))
        }
      }
    }
    shown <- c(a$counts[,"shown"],b$counts[,"shown"])
    paired <- function(r,j) {
      detect <- function(k) {
        y <- r$estimates[,k,]
        is.finite(y[1,]) & abs(y[1,]/y[2,]) > qnorm(.975)
      }
      d <- as.numeric(detect(j)) - detect(2L)
      c(mean(d),sd(d)/sqrt(length(d)))
    }
    do.call(rbind,lapply(1:3,function(j) {
      f <- paired(a,j)
      u <- paired(b,j)
      data.frame(p, model = models[j], mean_shown = mean(shown),
        score(a$estimates[,j,], b$estimates[,j,], b$beta),
        fpr_minus_one_way = f[1], fpr_diff_mcse = f[2], power_minus_one_way = u[1], power_diff_mcse = u[2])
    }))
  })
  res <- do.call(rbind,rows)
  write.csv(res,file.path(out,paste0("carryover_",phase,".csv")),row.names=FALSE)
  print(res[,c("id","model","fpr","power","coverage","decision","fail","uncertain")],row.names=FALSE)
  print(table(res$model,res$decision))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  path <- if (length(args) > 1L) args[2] else "validation"
  recount(args[1],path,if (length(args) > 2L) args[3] else path)
}
