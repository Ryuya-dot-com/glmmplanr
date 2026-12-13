# Diagnostic added after observing excess null rejections at 16 words.
# Fix all nuisance coefficients at their published values. Independent study seeds.
source("validation/monaghan/final_block.R")
focus <- data.frame(size=c(1L,2L,4L,4L,6L),term=c("mapping","mapping","mapping","local","language"))
control_grid <- expand.grid(id=1:5,delta=c(0,-5,5),block=1:16)
control_grid <- cbind(control_grid,focus[control_grid$id,])
control_grid <- cbind(control_grid,sizes5[control_grid$size,])
control_grid$first <- 7570000L+128L*(seq_len(nrow(control_grid))-1L)
rownames(control_grid) <- NULL
stopifnot(max(grid5$first)+127L<min(control_grid$first),
          all(diff(control_grid$first)==128L),max(control_grid$first)+127L<7630001L)

coefficient5 <- function(a) {
  k <- match(a$term,terms5)
  b <- reported
  # Numeric group codes 1 and 2 move both means. Use the root nearest
  # zero on the initial increasing branch, before ceiling compression.
  interval <- if(k==3L) c(-1,.9) else c(-6,6)
  b[k+1] <- if(a$delta==0) 0 else uniroot(function(z) {
    b[k+1] <- z
    marginal(b)[k]-a$delta
  },interval,tol=1e-11)$root
  stopifnot(abs(marginal(b)[k]-a$delta)<1e-7)
  b
}

# A null-calibrated cutoff for the label Wald statistic only. Estimate it from
# the earlier all-zero condition. Never relax the nominal normal cutoff.
wald_check <- function(models,a) {
  k <- match(a$term,terms5)
  previous <- function(world) {
    bs <- models$blocks[grid5$size==a$size & grid5$world==world]
    do.call(rbind,lapply(bs,function(b) t(b$fit[k,,])))
  }
  null <- previous("null")
  sim <- previous("published")
  z <- sort(abs(null[,1]/null[,2]))
  stopifnot(length(z)==2048L,all(is.finite(z)))
  cutoff <- if(a$term=="mapping") max(qnorm(.975),z[ceiling(.95*(length(z)+1))]) else NA_real_
  c(cutoff=cutoff,adjusted_rate=mean(abs(sim[,1]/sim[,2])>cutoff))
}
control_score <- function(path,out=path) {
  x <- readRDS(file.path(path,"final_controls.rds"))
  models <- readRDS(file.path(path,"final_block.rds"))
  stopifnot(identical(x$grid,control_grid),length(x$blocks)==240L,
            max(grid5$first)+127L<min(control_grid$first))
  for(i in seq_along(x$blocks)) {
    b <- x$blocks[[i]]
    stopifnot(identical(b$arm,control_grid[i,]),identical(b$beta,coefficient5(b$arm)),
              identical(b$valid,b$status=="ok"),length(b$valid)==128L)
  }
  tab <- do.call(rbind,lapply(1:15,function(i) {
    a <- control_grid[i,]
    k <- match(a$term,terms5)
    blocks <- x$blocks[control_grid$id==a$id & control_grid$delta==a$delta]
    z <- do.call(rbind,lapply(blocks,"[[","values"))
    ok <- unlist(lapply(blocks,"[[","valid"))
    stopifnot(nrow(z)==2048,all(is.finite(z[ok,])))
    stat <- abs(z[,1]/z[,2])
    reject <- if(a$delta==0) stat>qnorm(.975) else abs(z[,3])+qnorm(.96)*z[,4]<5
    r <- sum(ok & reject)
    ci <- binom.test(r,length(ok))$conf.int
    worst <- r+sum(!ok)
    alt <- if(a$delta==0 && a$term=="mapping") wald_check(models,a) else c(NA_real_,NA_real_)
    adjusted <- ok & stat>alt[1]
    fpr <- mean(adjusted)
    aci <- if(is.na(alt[1])) c(NA_real_,NA_real_) else binom.test(sum(adjusted),length(ok))$conf.int
    data.frame(a[c("term","n","j","delta")],logOR=coefficient5(a)[k+1],
      reps=length(ok),valid=sum(ok),error_count=r,error=r/length(ok),low=ci[1],high=ci[2],
      worst_rate=worst/length(ok),worst_upper=binom.test(worst,length(ok))$conf.int[2],
      cutoff=alt[1],adjusted_detection=alt[2],adjusted_error=fpr,
      adjusted_low=aci[1],adjusted_high=aci[2],row.names=NULL)
  }))
  print(tab[c("n","j","term","delta","error","low","high","cutoff","adjusted_detection","adjusted_error")],digits=4)
  write.csv(tab,file.path(out,"final_control_rates.csv"),row.names=FALSE)
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(args[1] %in% c("fit","score"))
  path <- args[2]
  if(args[1]=="fit") {
    run <- function(i) {
      a <- control_grid[i,]
      s <- schedule5(a$n,a$j)
      k <- match(a$term,terms5)
      beta <- coefficient5(a)
      f <- lapply(a$first+0:127,function(seed) fit5(s,sample5(s,beta,variances,seed)))
      z <- do.call(rbind,lapply(f,function(x) x$values[k,]))
      valid <- vapply(f,function(x) x$status=="ok",TRUE)
      cat(format(Sys.time(),"%T"),i,"/ 240 invalid",sum(!valid),"\n")
      list(arm=a,beta=beta,values=z,valid=valid,status=vapply(f,"[[","","status"))
    }
    cores <- if(.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("STUDY_CORES","8"))
    blocks <- parallel::mclapply(seq_len(nrow(control_grid)),run,mc.cores=cores,
      mc.preschedule=FALSE,mc.set.seed=FALSE)
    stopifnot(all(vapply(blocks,is.list,TRUE)))
    saveRDS(list(grid=control_grid,blocks=blocks),file.path(path,"final_controls.rds"))
  }
  control_score(path,if(length(args)>2L) args[3] else path)
}
