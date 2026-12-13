# Recreate the saved decisions, verify the scale of the inputs independently,
# and replay selected GLMM and paired data. Run from the package root.
source("validation/truth_decisions.R")
args <- commandArgs(TRUE)
model_dir <- if(length(args)) args[1] else "validation/monaghan"
form_dir <- if(length(args)) args[1] else "validation"
which_runs <- if(length(args)>1) args[2] else "both"
check_rows <- function(z) {
  stopifnot(all(z$invalid+z$both+z$neither+z$eq_only+z$diff_only==z$reps),
    all(abs(z$rate_diff-(z$diff_only+z$both)/z$reps)<1e-12),
    all(abs(z$rate_eq-(z$eq_only+z$both)/z$reps)<1e-12),
    all(abs(z$rate_both-z$both/z$reps)<1e-12),
    all(z$eq_low<=z$rate_eq & z$rate_eq<=z$eq_high),
    all(z$diff_low<=z$rate_diff & z$rate_diff<=z$diff_high),
    all(z$both_low<=z$rate_both & z$rate_both<=z$both_high),
    all(z$invalid==0L),all(z$mean_se>0))
  wide <- subset(z,margin==5)
  narrow <- subset(z,margin==3)
  stopifnot(identical(wide$delta,narrow$delta),identical(wide$rate_diff,narrow$rate_diff),
    all(wide$both>=narrow$both & wide$eq_only>=narrow$eq_only))
}
if(which_runs %in% c("forms","both")) {
  y <- read.csv(file.path(form_dir,"truth_forms.csv"))
  check_rows(y)
  pop <- readRDS("validation/parallel_forms.rds")
  original <- read.csv("validation/parallel_decisions.csv")
  stopifnot(sum(subset(y,source=="scenario" & margin==5)$reps)==2949120L,
            !anyDuplicated(y$seed[y$margin==5]))
  for(i in which(y$margin==5)) {
    a <- y[i,]
    if(a$source=="unshifted") {
      ref <- subset(original,case==a$pair & n==a$n)
      stopifnot(nrow(ref)==1L,a$both==ref$both,a$diff_only==ref$diff_only,a$eq_only==ref$eq_only)
    }
    if(a$n!=80L) next
    pair <- pop$cfg$selected$forms[[a$pair]]
    theta <- seq(-9,9,.02)
    w <- dnorm(theta)*.02
    # Independent mean and variance via conditional Bernoulli moments.
    pa <- prob(theta,pair$A)
    pb <- prob(theta,pair$B,a$shift)
    avg <- 4*rowSums(pb-pa)
    v <- 16*rowSums(pb*(1-pb)+pa*(1-pa))
    pm <- difference_law(pair,if(a$source=="scenario") a$delta else NA_real_)$mass
    stopifnot(abs(sum(avg*w)-a$delta)<1e-6,
              abs(sum(w*(v+(avg-a$delta)^2))-sum(pm*(4*(-25:25)-a$delta)^2))<1e-5)
    # The original item-response routine is independent of the multinomial sampler.
    if(a$source=="scenario" && a$delta %in% c(-5,0,2.5,5)) {
      test <- data.frame(balanced=TRUE,practice=0,shift=a$shift)
      item <- sim_form(test,pair,80L,10500000L+i,4096L)
      obs <- c(mean(abs(item$estimate/item$se)>qt(.975,item$df)),
               mean(abs(item$estimate)+qt(.96,item$df)*item$se<5))
      expct <- c(a$rate_diff,a$rate_eq)
      pooled <- (obs*nrow(item)+expct*a$reps)/(nrow(item)+a$reps)
      stopifnot(all(abs(obs-expct)<=5*sqrt(pooled*(1-pooled)*(1/nrow(item)+1/a$reps))+1/nrow(item)))
    }
  }
  cat("Paired inputs, response moments, anchors and independent item-level checks passed.\n")
}
if(which_runs %in% c("models","both")) {
  x <- read.csv(file.path(model_dir,"truth_models.csv"))
  check_rows(x)
  old <- read.csv("validation/monaghan/final_decisions.csv")
  stopifnot(isTRUE(all.equal(score_models(model_dir),x,tolerance=1e-10,check.attributes=FALSE)))
  raw <- readRDS(file.path(model_dir,"truth_grid.rds"))
  for(i in which(x$margin==5)) {
    a <- x[i,]
    k <- match(a$term,terms5)
    b <- unlist(a[c("intercept","log_mapping","log_local","log_language")],use.names=FALSE)
    # Calculate all eight probabilities and contrasts outside the quadrature code.
    p <- array(0,c(2,2,2))
    for(m in 1:2) for(l in 1:2) for(g in 1:2) {
      eta <- b[1]+(m-1)*b[2]+(l-1)*b[3]+g*b[4]
      p[m,l,g] <- integrate(function(u) plogis(eta+sqrt(1.27)*u)*dnorm(u),
                            -Inf,Inf,rel.tol=1e-11)$value
    }
    jp <- matrix(c(22,16,18,24),2)/80
    truth <- 100*c(sum((.4*p[1,,]+.6*p[2,,])*jp),
       sum((p[2,,]-p[1,,])*jp),sum((p[,2,]-p[,1,])*outer(c(.4,.6),c(38,42)/80)),
       sum((p[,,2]-p[,,1])*outer(c(.4,.6),c(.5,.5))))
    desired <- target
    desired[k+1] <- a$delta
    stopifnot(max(abs(desired-truth))<1e-7,abs(exp(b[k+1])-a$odds_ratio)<1e-7)
    if(a$source=="published") {
      ref <- subset(old,world=="published" & term==a$term & n==a$n & j==a$j)
      stopifnot(nrow(ref)==1L,ref$both==a$both,ref$neither==a$neither,ref$eq_only==a$eq_only)
    } else {
      j <- which(truth_grid$term==a$term & truth_grid$n==a$n & truth_grid$j==a$j &
                 truth_grid$delta==a$delta)
      stopifnot(length(j)==1L)
      first <- raw$blocks[[j]]
      s <- schedule5(a$n,a$j)
      replay <- fit5(s,sample5(s,beta_grid[j,],variances,first$first))
      stopifnot(isTRUE(all.equal(replay$values[k,],first$x[1,],tolerance=1e-7)))
    }
  }
  cat("All 66 truths, replayed GLMM studies and the six original contrasts verified.\n")
}
