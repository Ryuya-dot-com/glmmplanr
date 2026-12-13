# Sensitivity of plug-in results to finite GLMM reference counts.
# This bootstrap is conditional on observed outcome support (all fits valid).
source("validation/range_selection.R")
# Calculate all bootstrap replicates together, including the empirical inputs
# as column one. Sum the mutually exclusive survivor sets.
bootstrap_choice <- function(x,p,b,lim=limits(b,nrow(x)/K)) {
  n <- ncol(p)
  probability <- function(count, threshold) {
    desired <- ifelse(x$role=="target",threshold[1],threshold[2])
    z <- matrix(pbinom(desired-1,count,p,lower.tail=FALSE),nrow(x),n)
    t(vapply(seq_len(K),function(i) {
      s <- z[x$id==i,,drop=FALSE]
      Reduce(`*`,lapply(seq_len(nrow(s)),function(j)s[j,]))
    },numeric(n)))
  }
  keep <- probability(b$screen,lim$screen)
  pass <- lapply(seq_len(K),function(k) probability(b$verify,lim$bound[k,]))
  w <- matrix(0,K+1,n)
  for (mask in 0:(2^K-1)) {
    ok <- as.logical(intToBits(mask)[seq_len(K)])
    mass <- rep(1,n)
    for (i in seq_len(K)) mass <- mass * if(ok[i]) keep[i,] else 1-keep[i,]
    for (i in which(ok)) {
      success <- pass[[sum(ok)]][i,]
      w[i+1,] <- w[i+1,] + mass*success
      mass <- mass*(1-success)
    }
    w[1,] <- w[1,] + mass
  }
  stopifnot(max(abs(colSums(w)-1))<1e-10)
  sel <- colSums(w[-1,])
  joint <- colSums(w[-1,]^2)
  rbind(w,same_all=joint,same_selected=ifelse(sel>0,joint/sel^2,NA_real_))
}

if (sys.nframe()==0L) {
  archive <- readRDS("validation/range_selection.rds")
  N <- 2048L
  report <- list()
  for (nm in setdiff(names(cases), names(types))) {
    x <- archive$inputs[[nm]]
    stopifnot(all(x$v==1))
    seed <- 10640000L+match(nm,names(cases))
    set.seed(seed,kind="L'Ecuyer-CMRG")
    p <- cbind(x$good,matrix(rbinom(N*nrow(x),x$nsim,x$good)/x$nsim,nrow(x),N))
    for (i in which(jobs$case==nm)) {
      j <- jobs[i,]
      z <- archive$results[[i]]$checked
      w <- bootstrap_choice(x,p,budgets[j$budget,])
      stopifnot(max(abs(w[1:(K+1),1]-z$choices$exact)) < 1e-9,
                abs(w[K+2,1]-z$metrics$exact[z$metrics$metric=="same_all"])<1e-9)
      q <- t(apply(w[,-1],1,quantile,c(.025,.5,.975),na.rm=TRUE))
      report[[nm]][[j$budget]] <- data.frame(case=nm,budget=j$budget,seed=seed,
        metric=c("no_selection",paste0("choice_",seq_len(K)),"same_all","same_selected"),
        original=w[,1],low=q[,1],median=q[,2],high=q[,3],row.names=NULL)
    }
  }
  write.csv(do.call(rbind,lapply(report,function(z)do.call(rbind,z))),
            "validation/range_precision.csv",row.names=FALSE)
}
