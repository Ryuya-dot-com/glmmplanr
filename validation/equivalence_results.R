# Score saved draws without refitting. Exact binomial bounds for 20 joint checks.
source("validation/equivalence_study.R")

exact_bounds <- function(k,n,tail) {
  c(if (k == 0L) 0 else qbeta(tail,k,n-k+1),
    if (k == n) 1 else qbeta(1-tail,k+1,n-k))
}

score_draws <- function(est,se,valid,delta,alpha,margin=5,tail=.025) {
  n <- length(est)
  ok <- valid & is.finite(est) & is.finite(se) & se>0
  nv <- sum(ok)
  e <- est[ok]
  s <- se[ok]
  lo <- pnorm(-(e+margin)/s) < alpha
  hi <- pnorm((e-margin)/s) < alpha
  eq <- inside(e,s,alpha,-margin,margin)
  stopifnot(all(eq==(lo & hi)),length(valid)==n,length(se)==n)
  k <- sum(eq)
  rate <- exact_bounds(k,n,tail)
  worst <- exact_bounds(k+n-nv,n,tail)
  fit <- exact_bounds(nv,n,tail)
  role <- if (abs(delta)>=margin) "error" else if (abs(delta)<=2) "power" else "near"
  rule <- if (role=="error") {
    if (worst[2] <= .05) "pass" else if (worst[1] > .05) "fail" else "hold"
  } else if (role=="power") {
    if (rate[1] >= .80) "pass" else if (rate[2] < .80) "fail" else "hold"
  } else "descriptive"
  valid_rule <- if (fit[1]>=.99) "pass" else if (fit[2]<.99) "fail" else "hold"
  pct <- function(z) if (nv) mean(z) else NA_real_
  data.frame(delta,alpha,margin,n,n_valid=nv,valid_lo=fit[1],valid_hi=fit[2],
    lower_rejected=sum(lo),upper_rejected=sum(hi),equivalent=k,rate=k/n,rate_lo=rate[1],rate_hi=rate[2],
    worst_rate=(k+n-nv)/n,worst_lo=worst[1],worst_hi=worst[2],conditional=pct(eq),
    role,rule,valid_rule,bias=pct(e-delta),empirical_sd=sd(e),mean_se=pct(s),
    coverage90=pct(abs(e-delta)<=qnorm(.95)*s),coverage95=pct(abs(e-delta)<=qnorm(.975)*s),
    below90=pct(e+qnorm(.95)*s < delta),above90=pct(e-qnorm(.95)*s > delta),
    mean_width=pct(2*qnorm(1-alpha)*s),different=sum(abs(e)>qnorm(.975)*s),
    both=sum(eq & abs(e)>qnorm(.975)*s))
}

recount <- function(stage,path) {
  x <- readRDS(file.path(path,paste0("equivalence_",stage,".rds")))
  a <- make_arms(stage,x$settings$choice)
  stopifnot(identical(a,x$settings$arms),length(x$blocks)==nrow(a),
    !anyDuplicated(c(a$seed,a$order_seed)),identical(x$settings$ref,ref3))
  for (i in seq_along(x$blocks)) {
    b <- x$blocks[[i]]
    stopifnot(identical(b$arm,a[i,]),all(lengths(b[c("se","est","status")])==a$n[i]),
              all(nzchar(b$status) | (is.finite(b$est) & is.finite(b$se) & b$se>0)))
  }
  groups <- unique(a[c("allocation","people","words","delta")])
  do.call(rbind,lapply(seq_len(nrow(groups)),function(j) {
    g <- groups[j,]
    draws <- x$blocks[a$allocation==g$allocation & a$delta==g$delta]
    collect <- function(name) unlist(lapply(draws,"[[",name),use.names=FALSE)
    est <- collect("est")
    se <- collect("se")
    valid <- !nzchar(collect("status"))
    confirm <- stage=="confirm"
    do.call(rbind,lapply(if (confirm) x$settings$choice$alpha else levels_pp,function(alpha) {
      data.frame(g[1:3],score_draws(est,se,valid,g$delta,alpha,
        tail=if(confirm) .05/40 else .025),row.names=NULL)
    }))
  }))
}

# The wider 92% interval is fixed for selection to leave room below the 5% error cap.
# Screen on point estimates only. Never recycle a screen draw in the final check.
candidates <- function(tab) {
  a <- subset(tab,alpha==.04)
  r <- do.call(rbind,lapply(split(a,a$allocation),function(z) {
    stopifnot(identical(sort(z$delta),screen_grid))
    data.frame(z[1,1:3], alpha=.04, total=z$people[1]*z$words[1],
      max_error=max(z$worst_rate[z$role=="error"]),central=z$rate[z$delta==0],
      min_power=min(z$rate[z$role=="power"]),min_valid=min(z$n_valid/z$n))
  }))
  r$eligible <- with(r,max_error<=.05 & min_power>=.8 & min_valid>=.99)
  r[order(r$total,r$words),]
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stage <- args[1]
  path <- args[2]
  out <- if (length(args)>2L) args[3] else path
  stopifnot(stage %in% c("screen","expand","confirm"))
  tab <- recount(stage,path)
  write.csv(tab,file.path(out,paste0("equivalence_",stage,".csv")),row.names=FALSE)
  if (stage=="confirm") {
    stopifnot(nrow(tab)==11,all(tab$n==32768L),sum(tab$role=="error")==6L,sum(tab$role=="power")==3L)
    print(tab[c("delta","n_valid","equivalent","rate","rate_lo","worst_hi","rule","valid_rule","coverage90")],digits=5)
  } else {
    if (stage=="expand") tab <- rbind(recount("screen",path),tab)
    r <- candidates(tab)
    print(r,digits=5)
    write.csv(r,file.path(out,"equivalence_allocations.csv"),row.names=FALSE)
    if (any(r$eligible)) write.csv(r[which(r$eligible)[1],],file.path(out,"equivalence_choice.csv"),row.names=FALSE)
  }
}
