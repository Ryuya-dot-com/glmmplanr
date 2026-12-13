# Run from the package root. No download or full simulation needed.
source("validation/published_decisions.R")
source("validation/monaghan/final_controls.R")
args <- commandArgs(TRUE)
model_dir <- if(length(args)) args[1] else "validation/monaghan"
forms_dir <- if(length(args)) args[1] else "validation"
out <- tempfile()
dir.create(out)
models <- readRDS(file.path(model_dir,"final_block.rds"))
forms <- readRDS(file.path(forms_dir,"parallel_forms.rds"))
stopifnot(identical(models$settings$code,tools::md5sum("validation/monaghan/final_block.R")),
          identical(forms$code,tools::md5sum("validation/parallel_forms.R")))
controls <- readRDS(file.path(model_dir,"final_controls.rds"))
seeds <- function(g) unlist(lapply(g$first,function(k) k+0:127))
used <- c(seeds(models$settings$grid),seeds(controls$grid),7620000L,forms$grid$seed)
stopifnot(!anyDuplicated(used),length(used)==86016+1+21)
invisible(capture.output(summarize5(model_dir,out),summarize_forms(forms_dir,out),
                         control_score(model_dir,out)))
tab <- read.csv(file.path(out,"final_control_rates.csv"))
stopifnot(nrow(tab)==15L,sum(tab$reps)==30720L,all(tab$valid<=tab$reps),
          all(tab$worst_rate>=tab$error),all(tab$worst_upper>=tab$worst_rate))
# Recreate one complete new GLMM study per design and parameter condition.
for(x in list(models,controls)) for(b in x$blocks) {
  a <- b$arm
  if(a$block!=1L) next
  s <- schedule5(a$n,a$j)
  beta <- if(is.null(b$beta)) worlds[[a$world]] else b$beta
  y <- sample5(s,beta,variances,a$first)
  z <- fit5(s,y)
  if(is.null(b$beta)) {
    expected <- b$fit[,,1]
    got <- z$values
  } else {
    expected <- b$values[1,]
    got <- z$values[a$term,]
  }
  stopifnot(z$status==b$status[1],isTRUE(all.equal(unname(got),unname(expected),tolerance=1e-7)))
}
for(f in list.files(out)) {
  old <- file.path(if(startsWith(f,"final_")) model_dir else forms_dir,f)
  stopifnot(isTRUE(all.equal(read.csv(file.path(out,f)),read.csv(old),tolerance=1e-10)))
}
for(b in models$settings$worlds) {
  p <- vapply(drop(design$X_cells%*%b),function(x)
    integrate(function(z) plogis(x+sqrt(1.27)*z)*dnorm(z),-Inf,Inf,rel.tol=1e-11)$value,0.)
  stopifnot(max(abs(drop(crossprod(weights,p))*100-marginal(b)))<1e-7,
            abs(sum(p*mix*joint)*100-average5)<1e-7)
}
# Check the 48 comparator fits against the first eight retained studies per size.
compare <- read.csv(file.path(model_dir,"final_agreement.csv"))
stopifnot(nrow(compare)==144L,all(compare$converged),all(compare$native_status=="ok"),
          max(abs(compare$native_log-compare$beta))<.05,
          max(abs(compare$native_se-compare$se))<.01, !any(compare$singular),
          all((abs(compare$beta/compare$se)>qnorm(.975))==(abs(compare$native_log/compare$native_se)>qnorm(.975))))
print(summary(abs(compare$pp-compare$native_pp)))
cat("Wald decisions differing from grouped fits:",
    sum((abs(compare$beta/compare$se)>qnorm(.975))!=(abs(compare$native_log/compare$native_se)>qnorm(.975))),"\n")
# Verify marginal rates, conditional means and disagreement with a separate grid
# integration. Use independent polynomial multiplication for the pass probabilities.
p0 <- read.csv(file.path(forms_dir,"parallel_expected.csv"))
for(name in names(forms$cfg$selected$forms)) {
  pair <- forms$cfg$selected$forms[[name]]
  d <- subset(p0,case==name & cut==20)
  grid <- seq(-8,8,by=.02)
  probs <- lapply(pair,function(idx) {
    P <- sapply(idx,function(i) plogis(bank$a[i]*(grid-bank$b[i])))
    pass <- apply(P,1,function(p) {
      coeff <- 1
      for(v in p) coeff <- convolve(coeff,c(v,1-v),type="open")
      sum(coeff[21:26])
    })
    list(pass=pass,mean=rowMeans(P))
  })
  A <- probs$A
  B <- probs$B
  mean_grid <- function(z) sum(z*dnorm(grid))*.02
  stopifnot(abs(100*mean_grid(B$mean-A$mean)-d$gap)<1e-6,
    abs(mean_grid(A$pass)-d$pass_A)<1e-6,abs(mean_grid(B$pass)-d$pass_B)<1e-6,
    abs(mean_grid(A$pass+B$pass-2*A$pass*B$pass)-d$disagree)<1e-6)
}
r <- read.csv(file.path(forms_dir,"parallel_decisions.csv"))
for(i in seq_len(nrow(r))) {
  z <- forms$draws[[i]]
  g <- forms$grid[i,]
  a <- forms$cfg$cases[g$scenario,]
  replay <- sim_form(a,forms$cfg$selected$forms[[a$pair]],g$n,g$seed,64L)
  stopifnot(identical(replay,head(z,64L)),abs(mean(z$estimate)-r$true_pp[i])<.15,
    sum(abs(z$estimate)+qt(.96,z$df)*z$se<5)==r$supported[i])
  if(a$practice==0) {
    for(cut in c(18,20)) {
      ac <- if(cut==20) z$A20_only else z$A_only
      bc <- if(cut==20) z$B20_only else z$B_only
      ci <- function(k) binom.test(k,g$n,conf.level=.96)$conf.int
      exact <- vapply(1:10,function(k) {
        bounds <- ci(bc[k])-rev(ci(ac[k]))
        bounds[1]>-.05 && bounds[2]<.05
      },TRUE)
      stopifnot(identical(exact,pass_equivalence(ac[1:10],bc[1:10],g$n)))
    }
    exact_p <- vapply(seq_len(10L),function(k) {
      b <- z$A20_only[k]
      c <- z$B20_only[k]
      if(b+c==0L) 1 else binom.test(b,b+c)$p.value
    },0.)
    stopifnot(all((exact_p<.05)==(2*pbinom(pmin(z$A20_only,z$B20_only),z$A20_only+z$B20_only,.5)[1:10]<.05)))
  }
}
cat("Published effects, control seeds, study replays, independent fits, form membership, score probabilities and decisions verified.\n")
