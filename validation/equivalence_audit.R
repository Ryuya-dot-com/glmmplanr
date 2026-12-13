source("validation/equivalence_results.R")
args <- commandArgs(TRUE)
path <- if (length(args)) args[1] else "validation"
x <- readRDS(file.path(path,"equivalence_pilot.rds"))
for (r in x$blocks) {
 a <- r$arm
 cfg <- settings(a)
 ans <- evaluate_design_point(cfg$sp,a$people,a$words,nsim=a$n,stream_seeds=a$seed,keep_estimates=TRUE)
 y <- attr(ans,"estimates")
 stopifnot(max(abs(y$estimate-r$est),abs(y$std_error-r$se))<1e-9,all(y$valid==!nzchar(r$status)))
 for (alpha in levels_pp) {
   eq <- inside(r$est,r$se,alpha,-3,5)
   stopifnot(all(eq==inside(-r$est,r$se,alpha,-5,3)),
             all(eq==inside(r$est/100,r$se/100,alpha,-.03,.05)),
             all(eq==(pmax(pnorm(-(r$est+3)/r$se),pnorm((r$est-5)/r$se))<alpha)))
 }
}
stopifnot(!any(inside(c(0,0,0,NA),c(5/qnorm(.95),0,Inf,1),.05)))
cat("80 pilot fits reproduced via public API, both alpha values, asymmetric bounds, units, endpoints and failures checked\n")

# All failures must produce zero successes and worst-case error of one.
failed <- score_draws(c(NA,3),c(0,1),c(FALSE,FALSE),5,.04)
stopifnot(failed$n_valid==0,failed$rate==0,failed$worst_rate==1,is.na(failed$conditional))
marginal <- function(mu) integrate(function(z) dnorm(z)*
  (1/3+2/3*plogis(mu+sqrt(ref3$subj_sd^2+ref3$item_sd^2)*z)),-Inf,Inf,rel.tol=1e-11)$value
seen <- integer()
n <- 0L
for (stage in c("pilot","screen","expand","confirm")) {
  run <- readRDS(file.path(path,paste0("equivalence_",stage,".rds")))
  a <- run$settings$arms
  seen <- c(seen,a$seed,a$order_seed)
  for (i in which(!duplicated(a[c("allocation","delta")]))) {
    cfg <- settings(a[i,])
    stopifnot(abs(100*diff(vapply(cfg$sp$dgp$mu_cells,marginal,0.))-a$delta[i])<.001,
              all(check_order(cfg$schedule)$position==a$people[i]/2))
  }
  if (stage=="pilot") next
  n <- n+sum(a$n)
  rows <- read.csv(file.path(path,paste0("equivalence_",stage,".csv")))
  for (i in seq_len(nrow(rows))) {
    r <- rows[i,]
    blocks <- run$blocks[a$allocation==r$allocation & a$delta==r$delta]
    count <- function(b) {
      z <- pmax(pnorm((b$est-5)/b$se),pnorm((-b$est-5)/b$se))
      sum(!nzchar(b$status) & z<r$alpha)
    }
    k <- sum(vapply(blocks,count,0.))
    stopifnot(r$equivalent==k)
    if (stage=="confirm") {
      exact <- function(events) binom.test(events,r$n,conf.level=1-.05/20)$conf.int
      stopifnot(max(abs(exact(k)-c(r$rate_lo,r$rate_hi)),
        abs(exact(k+r$n-r$n_valid)-c(r$worst_lo,r$worst_hi)),
        abs(exact(r$n_valid)-c(r$valid_lo,r$valid_hi)))<1e-12)
    }
  }
}
stopifnot(n==514048L,!anyDuplicated(seen))
cat(n,"screen and holdout draws verified, exact bounds agree with binom.test\n")

# Include the two additional data-generating studies when auditing the full archive.
if (file.exists(file.path(path,"equivalence_heterogeneity.rds"))) {
  rd <- function(key,ext="rds") file.path(path,paste0("equivalence_",key,".",ext))
  core <- lapply(c("pilot","screen","expand","confirm"),function(s) readRDS(rd(s))$blocks)
  aux <- lapply(c("sensitivity","heterogeneity"),function(s) readRDS(rd(s)))
  get_a <- function(blocks) do.call(rbind,lapply(blocks,function(b) b$arm[c("seed","order_seed","n")]))
  all_arms <- do.call(rbind,lapply(c(core,aux),get_a))
  stopifnot(!anyDuplicated(unlist(all_arms[1:2])),sum(all_arms$n)==626688+80)
  for (s in c("sensitivity","heterogeneity")) {
    raw <- do.call(rbind,lapply(readRDS(rd(s)),function(b)
        data.frame(variant=b$arm$variant,delta=b$arm$delta,b$draws)))
    tab <- read.csv(rd(s,"csv"))
    for(i in 1:nrow(tab)) {
      r <- tab[i,]
      z <- raw[raw$mode==r$mode & raw$delta==r$delta,]
      if(s=="sensitivity") z <- z[z$variant==r$variant,]
      k <- sum(pmax(pnorm((z$est-5)/z$se),pnorm((-5-z$est)/z$se))<.04 & z$status=="")
      stopifnot(k==r$equivalent,nrow(z)==r$n,sum(z$status=="")==r$n_valid)
      ci <- binom.test(k,r$n,conf.level=if(s=="heterogeneity") 1-.05/16 else .95)$conf.int
      stopifnot(max(abs(ci-c(r$rate_lo,r$rate_hi)))<1e-12)
    }
  }
  cat(sum(all_arms$n)-80,"studies checked. ")
  cat("No duplicated response or order seeds. Secondary TOST decisions and intervals reproduced.\n")

}
