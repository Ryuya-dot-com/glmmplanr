# What can the error check resolve? Independent of the GLMM inputs.
source("validation/range_selection.R")
test_levels <- c(.025,.03,.04,.05)
controls <- c(.05,.06,.075)
sizes <- c(2000L,8192L,32768L)
m <- c(difference=6L,equivalence=11L,both=12L)
# Evaluate the maximum error count directly at the interval endpoints.
max_count <- function(n,tail,cap) {
  k <- qbinom(tail,n,cap)-1L
  ci <- inside("range_bounds")(c(k,k+1),rep(n,2),tail)
  stopifnot(ci$hi[1]<=cap,ci$hi[2]>cap)
  k
}
grid <- expand.grid(n=sizes,goal=names(m),survivors=c(1L,5L),cap=controls,stringsAsFactors=FALSE)
grid$tail <- .05/(4*grid$survivors*m[grid$goal])
grid$allowed <- mapply(max_count,grid$n,grid$tail,grid$cap)
grid$observed_limit <- grid$allowed/grid$n
# Largest true error with at least 80% chance to pass this single gate.
grid$rate_for_80 <- qbeta(.20,grid$allowed+1,grid$n-grid$allowed)
stopifnot(max(abs(pbinom(grid$allowed,grid$n,grid$rate_for_80)-.8)) < 1e-9)
for (r in c(.025,.03,.035,.04,.045,.05,.055,.06,.07,.075,.08)) {
  grid[[paste0("pass_per_1000_",round(1000*r))]] <- pbinom(grid$allowed,grid$n,r)
}

# Check other, independently simulated designs available in the archive.
benchmark <- function(name,n_subj,n_item,truth,d,rule) {
  do.call(rbind,lapply(test_levels,function(a) {
    valid <- d$valid & is.finite(d$estimate) & is.finite(d$std_error) & d$std_error>0
    d$valid <- valid
    score <- inside("range_counts")(d,
                                   a,a,5)
    event <- if(rule=="difference") score$n_difference else score$n_equivalent
    k <- event+sum(!valid)
    n <- length(valid)
    ci <- binom.test(k,n)$conf.int
    data.frame(source=name,n_subj,n_item,truth,rule,alpha=a,
      n,invalid=sum(!valid),count=k,rate=k/n,lo=ci[1],hi=ci[2])
  }))
}
fixed_checks <- function(f) {
  bank <- readRDS(paste0("validation/",f,".rds"))
  arms <- bank$settings$arms
  stopifnot(length(bank$blocks)==nrow(arms))
  do.call(rbind,lapply(c(-5,0,5),function(delta) {
    ii <- which(arms$delta==delta)
    d <- do.call(rbind,lapply(bank$blocks[ii],function(z) {
      stopifnot(z$arm$delta==delta)
      if(!is.null(z$draws)) return(z$draws)
      data.frame(estimate=z$est,std_error=z$se,valid=!nzchar(z$status))
    }))
    stopifnot(nrow(d)==32768)
    benchmark(f,arms$people[1],arms$words[1],delta,d,if(delta==0)"difference" else "equivalence")
  }))
}
published_checks <- function() {
  b <- readRDS("validation/monaghan/truth_grid.rds")
  t <- b$settings$truth
  do.call(rbind,lapply(which(t$delta==0),function(i) {
    z <- b$blocks[b$settings$blocks$i==i]
    d <- do.call(rbind,lapply(z,function(q)
      data.frame(estimate=q$x[,"pp"],std_error=q$x[,"pp_se"],valid=q$status=="ok")))
    stopifnot(nrow(d)==1024)
    benchmark(paste0("final_",t$term[i]),t$n[i],t$j[i],0,d,"difference")
  }))
}
if (sys.nframe()==0L) {
  extra <- rbind(fixed_checks("equivalence_confirm"),fixed_checks("reallocation_confirm"),
                 published_checks())
  write.csv(extra,"validation/default_transfer.csv",row.names=FALSE)
  write.csv(grid,"validation/default_limits.csv",row.names=FALSE)
  print(subset(grid,goal=="difference"&survivors==5)[c("n","cap","allowed","rate_for_80",
    "pass_per_1000_25","pass_per_1000_40","pass_per_1000_50","pass_per_1000_55")],digits=4)
  print(extra[extra$alpha==.05,c("source","n_subj","n_item","truth","rate","lo","hi")],digits=4)
}
