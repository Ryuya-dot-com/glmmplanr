# Recount the archived studies without fitting. An optional directory receives the tables.
if (!"package:glmmplanr" %in% search()) library(glmmplanr)
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else "validation"
runs <- c(readRDS("validation/order_planning.rds"), readRDS("validation/order_mixed.rds"),
          readRDS("validation/order_confirmation.rds"))
settings <- function(v) attr(v, "validation_settings")
stopifnot(identical(vapply(runs, function(v) settings(v)$seed, 0L),
  c(limited=776111L,limited_shift=776111L,shuffled=776112L,shuffled_shift=776112L,
    between=776113L,clean=776114L,mixed=776115L,mixed_shift=776115L,
    confirm=776211L,scheduled=776212L)))
# Recompute scheduled marginal differences by adaptive normal integration.
# The design has independent participant and item intercepts only.
probability <- function(sp, tr, profile, null) {
  g <- sp$dgp
  beta <- g$beta
  if (null) beta[sp$effect_col] <- if (profile == "scheduled")
    glmmplanr:::null_target_spec(sp)$true_beta else 0
  mu <- drop(g$design$X_cells %*% beta)[tr$cell_id]
  x <- (tr$trial_position-1)/23
  lapse <- rep(0, length(x))
  if (!profile %in% c("clean","confirm")) {
    mu <- mu - .4*x
    lapse <- .01 + .07*x
  }
  if (endsWith(profile,"_shift") || profile %in% c("between","scheduled")) {
    prev <- c("",head(as.character(tr$method),-1))
    mu <- mu + .4*(x > 0 & prev == "retrieval" & tr$method == "restudy")
  }
  sd <- sqrt(sum(g$tau_subj^2)+sum(g$tau_item^2))
  u <- unique(mu)
  p <- vapply(u, function(m) integrate(function(z) plogis(m + sd*z)*dnorm(z),
       -Inf, Inf, rel.tol=1e-11)$value, 0.)
  correct <- 1/3 + (1-lapse)*2/3*p[match(mu,u)]
  100*(mean(correct[tr$method=="retrieval"])-mean(correct[tr$method=="restudy"]))
}
check <- function(profile) {
  v <- runs[[profile]]
  s <- settings(v)
  sp <- s$spec
  d <- sp$dgp$design
  n <- if (profile=="confirm") 8192L else 4096L
  stopifnot(all(v$nsim == n), all(v$n_valid == n), s$alpha == .05, sp$engine=="bayes_laplace",
    sp$analysis_re=="intercept_only", s$failure_policy=="effective",
    v$scale[1]==if (profile=="scheduled") "pp" else "logit",
    all(v$true_target[2]>0), abs(v$true_target[1])<1e-8)
  sc <- generate_design_schedule(d,48,24)
  z <- check_order(sc)
  tr <- sc$trials
  tr <- tr[order(tr$subj_id,tr$trial_position),]
  i <- which(tr$trial_position>1)
  prev <- tr$method[i-1]
  now <- tr$method[i]
  stopifnot(all(z$position==48/d$n_cells), sum(z$starts)==48, sum(z$transitions)==1104,
    all(table(tr$subj_id,tr$item_id)==1), all(tr$subj_id[i]==tr$subj_id[i-1]))
  pp <- vapply(c(TRUE,FALSE),function(null) probability(sp,tr,profile,null),0.)
  stopifnot(abs(pp[2]-sp$true_prob_diff_pp)<1e-6)
  if (profile=="scheduled")
    stopifnot(abs(pp[1]) < 1e-7, abs(pp[2]-settings(runs$limited_shift)$spec$true_prob_diff_pp)<1e-6)
  do.call(rbind,lapply(1:2,function(j) {
    fit <- s$estimates[[j]]
    reject <- 2*pnorm(-abs(fit$estimate/fit$std_error)) < .05
    cover <- abs((fit$estimate-v$true_target[j])/fit$std_error) <= qnorm(.975)
    ci <- as.numeric(prop.test(sum(reject),n,correct=FALSE)$conf.int)
    stopifnot(all(fit$valid), nrow(fit)==n, mean(reject)==v$detection[j],
      mean(cover)==v$coverage[j], max(abs(ci-c(v$detection_lo[j],v$detection_hi[j])))<1e-10)
    data.frame(profile, condition=v$condition[j], scale=sp$scale, truth=v$true_target[j],
      scheduled_pp=if (abs(pp[j])<1e-9) 0 else pp[j],
      switches=sum(prev!=now), retrieval_to_restudy=sum(prev=="retrieval" & now=="restudy"),
      seed=s$seed, n, valid=sum(fit$valid), hits=sum(reject), detection=mean(reject),
      lo=ci[1], hi=ci[2], coverage=mean(cover), bias=mean(fit$estimate)-v$true_target[j],
      decision=summary(v)$decision)
  }))
}
summary_table <- do.call(rbind,lapply(names(runs),check))
grid <- (5:150)/1000
choices <- do.call(rbind,lapply(setdiff(names(runs),"confirm"),function(profile) {
  v <- runs[[profile]]
  ratio <- compare_alpha(v,grid,beta_ratio=4)
  loss <- compare_alpha(v,grid,cost_ratio=4,prior_null=.5)
  # Check every cutoff via tail probabilities, independently of the grid scorer.
  p <- lapply(settings(v)$estimates,function(x) 2*pnorm(-abs(x$estimate/x$std_error)))
  fp <- vapply(grid,function(a) mean(p$null<a),0.)
  beta <- vapply(grid,function(a) mean(p$planned>=a),0.)
  stopifnot(all(fp==ratio$false_positive), all(beta==ratio$beta),
            all(abs(beta-4*fp)==ratio$objective), all(loss$objective==2*fp+.5*beta))
  ix <- which(ratio$best_on_grid | loss$best_on_grid | ratio$candidate | loss$candidate)
  data.frame(profile,ratio[ix,c("alpha","false_positive","power","beta","ratio","null_ok","power_ok","coverage_ok")],
    ratio_best=ratio$best_on_grid[ix],ratio_candidate=ratio$candidate[ix],
    loss=loss$objective[ix],loss_best=loss$best_on_grid[ix],loss_candidate=loss$candidate[ix])
}))
stopifnot(identical(choices$alpha[choices$ratio_candidate],.018),
          identical(choices$alpha[choices$loss_candidate],.012))
independent <- compare_alpha(runs$confirm,c(.012,.018,.05),beta_ratio=4)
independent$loss <- 2*independent$false_positive + .5*independent$beta
independent$best_on_grid <- independent$candidate <- independent$objective <- NULL
# Paired uncertainty for loss at .012 minus loss at .018 on independent draws.
p <- lapply(settings(runs$confirm)$estimates,function(x) 2*pnorm(-abs(x$estimate/x$std_error)))
stopifnot(all(independent$null_hits==vapply(independent$alpha,function(a) sum(p$null<a),0)),
          all(independent$planned_hits==vapply(independent$alpha,function(a) sum(p$planned<a),0)))
diff0 <- 2*((p$null<.012)-(p$null<.018))
diff1 <- .5*((p$planned>=.012)-(p$planned>=.018))
print(c(loss_change=mean(diff0)+mean(diff1),mcse=sqrt((var(diff0)+var(diff1))/8192)))
write.csv(summary_table,file.path(out,"order_summary.csv"),row.names=FALSE)
write.csv(choices,file.path(out,"alpha_screening.csv"),row.names=FALSE)
write.csv(independent,file.path(out,"alpha_confirmation.csv"),row.names=FALSE)
print(summary_table)
print(independent)
