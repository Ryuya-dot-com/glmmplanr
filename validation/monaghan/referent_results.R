# Same-response comparisons and fresh, multiplicity-adjusted confirmation.
source("validation/monaghan/referents.R")

# Count inclusive rank-sum tails independently. Doubling midranks makes
# every sum an integer. Individual tied units still count separately.
rank_check <- function(scores,k) {
  r <- vapply(scores,function(v) 2*sum(scores<v)+sum(scores==v)+1,0)
  obs <- sum(r[seq_len(k)])
  ways <- matrix(0,k+1L,sum(r)+1L)
  ways[1,1] <- 1
  for(i in seq_along(r)) {
    rows <- seq_len(min(i,k))
    cols <- seq_len(ncol(ways)-r[i])
    ways[rows+1L,cols+r[i]] <- ways[rows+1L,cols+r[i]]+ways[rows,cols]
  }
  counts <- ways[k+1L,]
  stopifnot(sum(counts)==round(choose(length(r),k)))
  min(1,2*min(sum(counts[1:(obs+1)]),sum(counts[(obs+1):length(counts)]))/sum(counts))
}

get_blocks <- function(src,stage,grid,n) {
  x <- readRDS(file.path(src,paste0("referent_",stage,".rds")))
  s <- x$settings
  stopifnot(identical(s$md5,tools::md5sum(names(s$md5))),identical(grid,s$grid),
    identical(s$plans,plans),identical(s$reported,reported),identical(s$variances,variances),
    length(x$blocks)==nrow(grid),all(vapply(x$blocks,nrow,1L)==n))
  for(i in seq_along(x$blocks)) {
    z <- x$blocks[[i]]
    stopifnot(all(is.finite(z[,"gap"])),all(z[,"p"]>=0 & z[,"p"]<=1),
              all(abs(z[,"gap"])<=100))
    if(stage=="diagnostics") stopifnot(all(z$seed==grid$first[i]+0:127))
  }
  x$blocks
}

# Rebuild one trial set for every diagnostic cell, including the archived
# seeds. Split eight trials per object without using the generator's mask.
check_pairs <- function(blocks) {
  for(i in which(diagnostics$block==1)) {
    a <- diagnostics[i,]
    p <- plans[a$plan,]
    s <- schedule5(p$n,p$j)
    b <- label_beta(a$effect)
    y <- shared_sample(s,b,a$first,a$rho)
    if(a$rho==0) stopifnot(identical(y,sample5(s,b,variances,a$first)))
    cells <- array(y,c(8,p$objects,p$n))
    counts <- apply(cells[1:4,,,drop=FALSE],2,sum)
    test <- rank_check(counts,p$single)
    f <- fit5(s,y)
    z <- blocks[[i]][1,]
    stopifnot(all(counts==scores_from_trials(y,keep_trials(s),p$n,p$objects)),
      abs(z$p-test)<1e-10, f$status==z$status,
      isTRUE(all.equal(unname(f$values[1,1:2]),c(z$estimate,z$se),tolerance=1e-7)))
  }
}

paired_rates <- function(blocks) {
  do.call(rbind,lapply(which(diagnostics$block==1),function(i) {
    a <- diagnostics[i,]
    plan <- plans[a$plan,]
    z <- do.call(rbind,blocks[diagnostics$plan==a$plan & diagnostics$effect==a$effect &
                               diagnostics$rho==a$rho])
    ok <- with(z,status=="ok" & is.finite(estimate) & is.finite(se) & se>0)
    w <- abs(z$estimate/z$se)
    J <- plan$j
    thresholds <- c(wald05=qnorm(.975),wald04=qnorm(.98),scaled=qt(.98,J-2)*sqrt(J/(J-2)))
    decisions <- cbind(outer(w,thresholds,">") & ok,objects=z$p<=.04)
    colnames(decisions) <- c(names(thresholds),"objects")
    stopifnot(nrow(z)==2048L,!anyNA(decisions))
    do.call(rbind,lapply(colnames(decisions),function(method) {
      d <- decisions[,method]
      base <- decisions[,1]
      ci <- bounds(sum(d),length(d),.025)
      data.frame(plan,a[c("effect","rho","archive")],method,reps=length(d),
        valid=if(method=="objects") length(d) else sum(ok),
        reject=sum(d),rate=mean(d),low=ci[1],high=ci[2],
        worst=if(method=="objects") mean(d) else mean(d | !ok),
        both=sum(d & base),only_method=sum(d & !base),only_wald=sum(!d & base),
        difference=mean(d-base),paired_mcse=sd(d-base)/sqrt(length(d)),
        mean_gap=mean(z$gap),row.names=NULL)
    }))
  }))
}

confirm_rates <- function(blocks) {
  do.call(rbind,lapply(which(confirm$block==1),function(i) {
    a <- confirm[i,]
    plan <- plans[a$plan,]
    z <- do.call(rbind,blocks[confirm$plan==a$plan & confirm$effect==a$effect])
    k <- sum(z[,"p"]<=.04)
    n <- nrow(z)
    ci <- bounds(k,n)
    other <- binom.test(k,n,conf.level=1-2*tail_mc)$conf.int
    truth <- unname(marginal(label_beta(a$effect))[1])
    se <- sd(z[,"gap"])/sqrt(n)
    stopifnot(n==32768L,max(abs(ci-other))<1e-10,abs(mean(z[,"gap"])-truth)<5*se)
    delta <- if(a$effect==0) .05-rev(ci) else ci-.80
    data.frame(plan,effect=a$effect,true_pp=truth,mean_pp=mean(z[,"gap"]),mean_pp_mcse=se,
      reps=n,reject=k,rate=k/n,low=ci[1],high=ci[2],
      result=if(delta[1]>=0) "met" else if(delta[2]<0) "missed" else "uncertain",row.names=NULL)
  }))
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  src <- if(length(args)) args[1] else "validation/monaghan"
  out <- if(length(args)>1) args[2] else src
  # Independent tie fixtures, including a degenerate null.
  for(y in list(c(0,1,1,3,2,3,3,4,4,5),rep(8,10),1:10,rep(1:10,4))) {
    k <- length(y)*.4
    stopifnot(abs(rank_check(y,k)-object_p(y,k))<1e-10)
  }
  x <- get_blocks(src,"diagnostics",diagnostics,128L)
  check_pairs(x)
  d <- paired_rates(x)
  stopifnot(nrow(d)==64L,sum(d$reps[d$method=="wald05" & d$archive=="new"])==18432L,
            all(d$reject==d$both+d$only_method))
  retained <- subset(d,archive!="new" & method=="wald05")
  rates_old <- read.csv(file.path(src,"final_decisions.csv"))
  null_old <- read.csv(file.path(src,"final_control_rates.csv"))
  for(i in seq_len(nrow(retained))) {
    a <- retained[i,]
    expected <- if(a$effect==0) {
      subset(null_old,term=="mapping" & delta==0 & n==a$n & j==a$j)$error_count
    } else {
      subset(rates_old,term=="mapping" & world=="published" & n==a$n & j==a$j)$detected
    }
    stopifnot(length(expected)==1L,a$reject==expected)
  }
  print(subset(d,method=="objects",select=c(n,j,rho,effect,rate,difference,paired_mcse)),digits=5)
  write.csv(d,file.path(out,"referent_paired.csv"),row.names=FALSE)
  x <- get_blocks(src,"confirm",confirm,1024L)
  for(i in which(confirm$block==1)) {
    stopifnot(identical(one_confirmation(confirm[i,]),x[[i]]))
  }
  tab <- confirm_rates(x)
  stopifnot(sum(tab$reps)==393216L,nrow(tab)==12L)
  print(tab[c("n","j","effect","rate","low","high","result")],digits=5)
  write.csv(tab,file.path(out,"referent_confirm.csv"),row.names=FALSE)
}
