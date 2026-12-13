# One count per study, with the overlap retained. Pointwise simulation intervals.
source("validation/monaghan/final_block.R")
source("validation/parallel_forms.R")

rates <- function(different,est,se,df=Inf,valid=TRUE) {
  n <- length(est)
  ok <- valid & is.finite(est) & is.finite(se) & se>0 & !is.na(different) & df>0
  stopifnot(!anyNA(ok),length(se)==n,length(different)==n)
  diff <- ok & different
  equivalence <- function(m) {
    half <- qt(.96,df)*se
    inside <- ok & est-half > -m & est+half < m
    p <- pmax(pt((est-m)/se,df),pt((-est-m)/se,df))
    stopifnot(all(inside==(ok & p<.04)))
    inside
  }
  eq <- equivalence(5)
  ci <- function(x) as.numeric(binom.test(sum(x),n)$conf.int)
  a <- ci(diff)
  b <- ci(eq)
  joint <- c(sum(diff & !eq),sum(!diff & eq),sum(diff & eq),sum(ok & !diff & !eq))
  stopifnot(sum(joint)==sum(ok))
  data.frame(reps=n,valid=sum(ok),invalid=sum(!ok),detected=sum(diff),rate_diff=mean(diff),
    diff_low=a[1],diff_high=a[2],supported=sum(eq),rate_eq=mean(eq),eq_low=b[1],eq_high=b[2],
    diff_only=joint[1],eq_only=joint[2],both=joint[3],neither=joint[4],
    rate_eq3=mean(equivalence(3)),worst_eq=mean(eq | !ok),worst_diff=mean(diff | !ok),
    mean_pp=mean(est[ok]),empirical_sd=sd(est[ok]),mean_se=mean(se[ok]))
}

write_summary <- function(d,key,out) write.csv(d,file.path(out,paste0(key,".csv")),row.names=FALSE)
summarize5 <- function(path,out) {
  x <- readRDS(file.path(path,"final_block.rds"))
  stopifnot(identical(x$settings$grid,grid5),identical(x$settings$table,tab5),
    identical(x$settings$weights,weights),length(x$blocks)==nrow(grid5),
    !anyDuplicated(unlist(lapply(grid5$first,function(z) z+0:127))))
  for(i in seq_along(x$blocks)) stopifnot(identical(x$blocks[[i]]$arm,grid5[i,]),
    identical(dim(x$blocks[[i]]$fit),c(3L,4L,128L)))
  groups <- unique(grid5[c("size","world","n","j")])
  all <- do.call(rbind,lapply(seq_len(nrow(groups)),function(i) {
    g <- groups[i,]
    bs <- x$blocks[grid5$world==g$world & grid5$size==g$size]
    beta <- x$settings$worlds[[g$world]]
    truth <- marginal(beta)
    singular <- unlist(lapply(bs,"[[","singular"))
    ok <- unlist(lapply(bs,"[[","status"))=="ok"
    stopifnot(length(ok)==if(g$world=="half") 1024L else 2048L)
    fits <- lapply(1:3,function(k) do.call(rbind,lapply(bs,function(b) t(b$fit[k,,]))))
    ps <- sapply(fits,function(m) 2*pnorm(-abs(m[,1]/m[,2])))
    holm <- t(apply(ps,1,p.adjust,method="holm",n=3L))
    do.call(rbind,lapply(1:3,function(k) {
      m <- fits[[k]]
      good <- ok & is.finite(m[,1]) & is.finite(m[,2]) & m[,2]>0
      r <- rates(ps[,k]<.05,m[,3],m[,4],valid=good)
      z <- good & is.finite(m[,3]) & is.finite(m[,4]) & m[,4]>0
      data.frame(g,term=terms5[k],true_logOR=beta[k+1],true_pp=unname(truth[k]),r,
        holm_rate=mean(good & holm[,k]<.05),singular=sum(singular),
        diff_no_singular=mean(good & !singular & ps[,k]<.05),
        pp_coverage95=mean(abs(m[z,3]-truth[k])<=qnorm(.975)*m[z,4]),
        log_coverage95=mean(abs(m[z,1]-beta[k+1])<=qnorm(.975)*m[z,2]),
        row.names=NULL)
    }))
  }))
  stopifnot(nrow(all)==90L,sum(all$reps)/3==55296L)
  write_summary(all,"final_decisions",out)
  # Table 5 limits substituted one at a time, not simultaneous population intervals.
  ci_or <- rbind(c(.31,1.04),c(.59,1.53),c(.76,1.95))
  risk <- do.call(rbind,lapply(1:3,function(k) {
    d <- vapply(ci_or[k,],function(o) {
      b <- reported
      b[k+1] <- log(o)
      unname(marginal(b)[k])
    },0.)
    data.frame(term=terms5[k],p_table=c(.068,.842,.422)[k],OR=exp(reported[k+1]),
      low_OR=ci_or[k,1],high_OR=ci_or[k,2],pp=marginal(reported)[k],
      refit_pp=marginal(log(tab5$refit[1:4]),tab5$refit[5:6])[k],low_scenario=d[1],high_scenario=d[2])
  }))
  write_summary(risk,"final_inputs",out)
  independent <- read.csv(file.path(path,"final_check.csv"))
  check <- do.call(rbind,lapply(1:6,function(k) {
    b <- x$blocks[[k]]
    do.call(rbind,lapply(1:8,function(i) {
      z <- subset(independent,seed==b$arm$first+i-1L)
      f <- b$fit[,,i]
      stopifnot(identical(z$term,terms5))
      data.frame(n=b$arm$n,j=b$arm$j,z,native_log=f[,1],native_se=f[,2],
        native_pp=f[,3],native_status=b$status[i],row.names=NULL)
    }))
  }))
  write_summary(check,"final_agreement",out)
  print(subset(all,world=="published",select=c(n,j,term,valid,rate_diff,rate_eq,rate_eq3,both,neither)),digits=4)
}

# An exploratory equivalence test for the paired population pass-rate gap.
# P(B passes) - P(A passes) = P(B only) - P(A only). For each direction
# combine two one-sided 98% exact bounds. The union bound gives >=96%
# one-sided coverage without assuming independent marginal counts.
pass_equivalence <- function(a,b,n,margin=.05) {
  k <- 0:n
  lo <- c(0,qbeta(.02,k[-1],n-k[-1]+1))
  hi <- 1-rev(lo)
  stopifnot(all(a>=0 & b>=0 & a+b<=n))
  lo[b+1]-hi[a+1] > -margin & hi[b+1]-lo[a+1] < margin
}

summarize_forms <- function(path,out) {
  x <- readRDS(file.path(path,"parallel_forms.rds"))
  sel <- x$cfg$selected
  cfg <- x$cfg$cases
  stopifnot(identical(x$bank,bank),identical(sel,select_pairs()),nrow(x$grid)==21L,
            !anyDuplicated(x$grid$seed),length(x$draws)==21)
  chosen <- data.frame(bank[c("item_id","frequency_band")])
  for(name in names(sel$forms)) chosen[[name]] <- ifelse(1:50 %in% sel$forms[[name]]$A,"A","B")
  write_summary(chosen,"parallel_items",out)
  profiles <- do.call(rbind,lapply(names(sel$forms),function(name)
    data.frame(pair=name,curve(sel$forms[[name]]))))
  write_summary(profiles,"parallel_profiles",out)
  pop <- do.call(rbind,lapply(seq_len(nrow(cfg)),function(i)
    form_expectations(cfg[i,],sel$forms[[cfg$pair[i]]])))
  stopifnot(max(abs(subset(pop,cut==18)$gap[3:5]-c(0,-5,5)))<1e-7)
  write_summary(pop,"parallel_expected",out)
  mc <- function(b,c) pmin(1,2*pbinom(pmin(b,c),b+c,.5))<.05
  results <- do.call(rbind,lapply(seq_along(x$draws),function(i) {
    z <- x$draws[[i]]
    g <- x$grid[i,]
    a <- cfg[g$scenario,]
    stopifnot(nrow(z)==4096L,all(z$df>0))
    expected <- pop[pop$case==a$case & pop$cut==18,]
    d <- rates(abs(z$estimate)>qt(.975,z$df)*z$se,z$estimate,z$se,z$df)
    data.frame(a,n=g$n,true_pp=expected$gap,d,
      coverage95=mean(abs(z$estimate-expected$gap)<=qt(.975,z$df)*z$se),
      disagreement18=mean(z$A_only+z$B_only)/g$n,
      disagreement20=mean(z$A20_only+z$B20_only)/g$n,
      pass_eq18=if(a$practice==0) mean(pass_equivalence(z$A_only,z$B_only,g$n)) else NA_real_,
      pass_eq20=if(a$practice==0) mean(pass_equivalence(z$A20_only,z$B20_only,g$n)) else NA_real_,
      mcnemar18=if(a$practice==0) mean(mc(z$A_only,z$B_only)) else NA_real_,
      mcnemar20=if(a$practice==0) mean(mc(z$A20_only,z$B20_only)) else NA_real_,
      row.names=NULL)
  }))
  stopifnot(sum(results$reps)==86016L)
  write_summary(results,"parallel_decisions",out)
  print(results[c("case","n","true_pp","rate_diff","rate_eq","rate_eq3","disagreement18","mcnemar20")],digits=4)
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(args[1] %in% c("models","forms"))
  run <- if(args[1]=="models") summarize5 else summarize_forms
  run(args[2],if(length(args)>2L) args[3] else args[2])
}
