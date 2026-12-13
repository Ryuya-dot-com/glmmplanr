# Use the same two decisions on each trial set. Intervals describe study
# frequencies conditional on inputs, not uncertainty in a published effect.
source("validation/monaghan/truth_grid.R")
source("validation/parallel_forms.R")

study_counts <- function(stat,est,se,df,delta,valid=TRUE) {
  n <- length(est)
  ok <- valid & is.finite(stat) & is.finite(est) & is.finite(se) & se>0 & df>0
  stopifnot(!anyNA(ok),sum(ok)>0)
  different <- ok & abs(stat)>qt(.975,df)
  stopifnot(all(different==(ok & 2*pt(-abs(stat),df)<.05)))
  half <- qt(.96,df)*se
  simple <- function(z) {
    ci <- binom.test(sum(z),n)$conf.int
    c(mean(z),ci[1],ci[2])
  }
  d <- simple(different)
  do.call(rbind,lapply(c(5,3),function(m) {
    eq <- ok & est-half> -m & est+half<m
    p <- pmax(pt((est-m)/se,df),pt((-est-m)/se,df))
    stopifnot(all(eq==(ok & p<.04)))
    e <- simple(eq)
    together <- simple(eq & different)
    four <- c(sum(eq & !different),sum(eq & different),sum(!eq & different),
              sum(ok & !eq & !different))
    stopifnot(sum(four)==sum(ok),sum(four[1:2])==sum(eq),sum(four[2:3])==sum(different))
    data.frame(margin=m,reps=n,invalid=sum(!ok),eq_only=four[1],both=four[2],
      diff_only=four[3],neither=four[4],rate_eq=e[1],eq_low=e[2],eq_high=e[3],
      rate_diff=d[1],diff_low=d[2],diff_high=d[3],rate_both=together[1],
      both_low=together[2],both_high=together[3],worst_diff=mean(!ok|different),
      worst_eq=mean(!ok|eq),mean_pp=mean(est[ok]),sd_pp=sd(est[ok]),
      mean_se=mean(se[ok]),coverage92=mean(abs(est[ok]-delta)<=half[ok]))
  }))
}

score_models <- function(path) {
  x <- readRDS(file.path(path,"truth_grid.rds"))
  stopifnot(identical(x$settings,version_grid),length(x$blocks)==nrow(batches))
  old <- readRDS("validation/monaghan/final_block.rds")
  stopifnot(identical(old$settings$grid,grid5),identical(old$settings$worlds$published,reported))
  for(h in seq_along(x$blocks)) {
    v <- x$blocks[[h]]
    stopifnot(v$first==truth_grid$first[batches$i[h]]+batches$offset[h],
              length(v$status)==64,nrow(v$x)==64L)
  }
  format_model <- function(a,b,out,status,singular,source) {
    k <- match(a$term,terms5)
    z <- study_counts(out[,1]/out[,2],out[,3],out[,4],Inf,a$delta,
                      status=="ok" & out[,2]>0)
    data.frame(term=a$term,n=a$n,j=a$j,source,delta=a$delta,odds_ratio=exp(b[k+1]),
      intercept=b[1],log_mapping=b[2],log_local=b[3],log_language=b[4],
      singular=sum(singular),z,row.names=NULL)
  }
  fresh <- do.call(rbind,lapply(seq_len(nrow(truth_grid)),function(i) {
    bs <- x$blocks[batches$i==i]
    format_model(truth_grid[i,],beta_grid[i,],do.call(rbind,lapply(bs,"[[","x")),
      unlist(lapply(bs,"[[","status")),unlist(lapply(bs,"[[","singular")),"scenario")
  }))
  original <- do.call(rbind,lapply(which(truth_grid$delta==0),function(i) {
    a <- truth_grid[i,]
    k <- match(a$term,terms5)
    a$delta <- target[1+k]
    bs <- old$blocks[grid5$world=="published" & grid5$size==a$size]
    format_model(a,reported,do.call(rbind,lapply(bs,function(v) t(v$fit[k,,]))),
      unlist(lapply(bs,"[[","status")),unlist(lapply(bs,"[[","singular")),"published")
  }))
  stopifnot(sum(fresh$reps)/2==67584L,nrow(original)==12L)
  rbind(fresh,original)
}

# Obtain the joint distribution for a shared learner before collapsing it
# to the score difference. Multiplying unconditional marginals loses pairing.
difference_law <- function(pair,delta) {
  a <- prob(gh$nodes,pair$A)
  gap <- function(s) 100*sum(gh$weights*rowMeans(prob(gh$nodes,pair$B,s)-a))
  s <- if(is.na(delta)) 0 else uniroot(function(x) gap(x)-delta,c(-4,4),tol=1e-12)$root
  b <- prob(gh$nodes,pair$B,s)
  joint <- crossprod(score_pmf(a),gh$weights*score_pmf(b))
  mass <- drop(rowsum(as.vector(joint),as.vector(col(joint)-row(joint))))
  ab <- 100*colSums(gh$weights*cbind(rowMeans(a),rowMeans(b)))
  stopifnot(length(mass)==51L,min(mass)>=0,abs(sum(mass)-1)<1e-10,
            abs(sum(mass*(-25:25)*4)-gap(s))<1e-8,is.na(delta)||abs(gap(s)-delta)<1e-8)
  list(mass=mass,shift=s,delta=gap(s),mean_A=ab[1],mean_B=ab[2],
       pass_gap20=100*(sum(joint[,21:26])-sum(joint[21:26,])))
}

simulate_paired <- function(mass,n,seed,reps=32768L) {
  set.seed(seed,"Mersenne-Twister","Inversion","Rejection")
  h <- n/2L
  values <- 4*(-25:25)
  arm <- function() {
    counts <- rmultinom(reps,h,mass)
    avg <- drop(crossprod(values,counts))/h
    v <- (drop(crossprod(values^2,counts))/h-avg^2)/(h-1)
    list(average=avg,v=v,first=rep(values,counts[,1]))
  }
  a <- arm()
  b <- arm()
  estimate <- (a$average+b$average)/2
  se <- sqrt(a$v+b$v)/2
  df <- (h-1)*(a$v+b$v)^2/(a$v^2+b$v^2)
  # The stratified t statistic equals Welch's statistic on AB and negated BA.
  check <- t.test(a$first,-b$first)
  stopifnot(abs(check$statistic-estimate[1]/se[1])<1e-8,abs(check$parameter-df[1])<1e-7)
  data.frame(estimate,se,df)
}

score_forms <- function() {
  x <- readRDS("validation/parallel_forms.rds")
  stopifnot(identical(x$bank,bank),identical(x$cfg$selected,select_pairs()))
  pairs <- x$cfg$selected$forms
  grid <- expand.grid(pair=names(pairs),delta=c(test_points,NA_real_),n=c(80L,320L,1280L),
                      stringsAsFactors=FALSE)
  do.call(rbind,lapply(seq_len(nrow(grid)),function(i) {
    a <- grid[i,]
    pop <- difference_law(pairs[[a$pair]],a$delta)
    seed <- 10400000L+i
    if(is.na(a$delta)) {
      j <- which(x$grid$n==a$n & x$cfg$cases$case[x$grid$scenario]==a$pair)
      stopifnot(length(j)==1L)
      z <- x$draws[[j]]
      seed <- x$grid$seed[j]
    } else {
      z <- simulate_paired(pop$mass,a$n,seed)
    }
    delta <- if(is.na(a$delta)) pop$delta else a$delta
    r <- study_counts(z$estimate/z$se,z$estimate,z$se,z$df,delta)
    data.frame(pair=a$pair,n=a$n,source=if(is.na(a$delta)) "unshifted" else "scenario",
      delta,shift=pop$shift,mean_A=pop$mean_A,mean_B=pop$mean_B,pass_gap20=pop$pass_gap20,
      seed,r,row.names=NULL)
  }))
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  what <- match.arg(args[1],c("forms","models"))
  out <- if(length(args)>2L) args[3] else args[2]
  z <- if(what=="models") score_models(args[2]) else score_forms()
  stopifnot(!anyNA(z),all(z$reps==z$invalid+z$eq_only+z$both+z$diff_only+z$neither))
  write.csv(z,file.path(out,paste0("truth_",what,".csv")),row.names=FALSE)
  print(aggregate(cbind(reps,invalid)~source,subset(z,margin==5),sum))
}
