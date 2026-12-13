# Paired marginal homogeneity across the two existing decision cuts.
# Fixed item parameters. A and B are conditionally independent given ability.
source("validation/parallel_forms.R")
pair_setup <- readRDS("validation/parallel_forms.rds")
stopifnot(identical(pair_setup$bank,bank),identical(pair_setup$cfg$selected,select_pairs()))
pairs <- pair_setup$cfg$selected$forms
old <- read.csv("validation/parallel_expected.csv")
band_probs <- function(pair,theta,w) {
  each <- lapply(pair,function(items) {
    d <- score_pmf(prob(theta,items))
    cbind(rowSums(d[,1:18]),rowSums(d[,19:20]),rowSums(d[,21:26]))
  })
  joint <- crossprod(each$A,each$B*w)
  pass_a <- each$A[,3]
  pass_b <- each$B[,3]
  mismatch <- sum(w*(pass_a+pass_b-2*pass_a*pass_b))
  repeat_mean <- sum(w*(pass_a*(1-pass_a)+pass_b*(1-pass_b)))
  gap <- sum(w*(rowMeans(prob(theta,pair$B))-rowMeans(prob(theta,pair$A))))
  stopifnot(max(abs(rowSums(joint)-drop(crossprod(w,each$A))))<1e-10,
    max(abs(colSums(joint)-drop(crossprod(w,each$B))))<1e-10,
    abs(sum(joint)-1)<1e-10,min(joint)>0,
    abs(mismatch-repeat_mean-sum(w*(pass_b-pass_a)^2))<1e-10)
  list(joint=joint,gap=100*gap,mismatch=mismatch,repeat_mean=repeat_mean)
}
# An equal-margins control with asymmetric crossovers. Adding the cycle
# preserves the common margins and all three pairwise off-diagonal sums.
null_bands <- function(p) {
  z <- (p+t(p))/2
  cycle <- matrix(c(0,1,-1,-1,0,1,1,-1,0),3)
  x <- z+cycle*min(z[cycle!=0])/2
  stopifnot(min(x)>0,max(abs(rowSums(x)-colSums(x)))<1e-12,
    max(abs(x+t(x)-p-t(p)))<1e-12,max(abs(x-t(x)))>0)
  x
}
# Vectorised Stuart-Maxwell statistic. Each column is one paired table,
# flattened in column-major order with A in rows and B in columns.
stuart_maxwell <- function(x) {
  ab <- x[2,]+x[4,]
  ac <- x[3,]+x[7,]
  bc <- x[6,]+x[8,]
  a <- x[4,]+x[7,]-x[2,]-x[3,]
  b <- x[2,]+x[8,]-x[4,]-x[6,]
  den <- ab*ac+bc*(ab+ac)
  q <- ((ab+bc)*a^2+2*ab*a*b+(ab+ac)*b^2)/den
  q[den==0] <- NA_real_
  q
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  out <- if(length(args)) args[1] else "validation"
  design <- expand.grid(pair=names(pairs),mu=c(0,-1,1),stringsAsFactors=FALSE)
  scenarios <- expand.grid(id=1:6,n=c(80,320,1280),control=c(FALSE,TRUE))
  R <- 32768L
  tail_prob <- .05/(2*nrow(scenarios))
  profiles <- lapply(seq_len(nrow(design)),function(i) {
    a <- design[i,]
    pair <- pairs[[a$pair]]
    z <- band_probs(pair,gh$nodes+a$mu,gh$weights)
    # Independent fixed-grid integration of all nine population probabilities.
    u <- seq(-9,9,by=.02)
    alt <- band_probs(pair,u+a$mu,dnorm(u)*.02)
    stopifnot(max(abs(z$joint-alt$joint))<1e-6,abs(z$gap-alt$gap)<1e-6)
    if(a$mu==0) {
      ref <- subset(old,case==a$pair & cut==20)
      stopifnot(nrow(ref)==1L,abs(ref$gap-z$gap)<1e-8,abs(ref$disagree-z$mismatch)<1e-8,
        abs(ref$pass_A-sum(z$joint[3,]))<1e-8,abs(ref$pass_B-sum(z$joint[,3]))<1e-8)
    }
    z
  })
  pop <- do.call(rbind,lapply(seq_len(nrow(design)),function(i) {
    z <- profiles[[i]]
    a <- rowSums(z$joint)
    b <- colSums(z$joint)
    data.frame(design[i,],gap=z$gap,A_low=a[1],A_mid=a[2],A_high=a[3],
      B_low=b[1],B_mid=b[2],B_high=b[3],pass_gap_pp=100*(b[3]-a[3]),
      band_disagreement=1-sum(diag(z$joint)),pass_disagreement=z$mismatch,
      repeat_mean=z$repeat_mean,excess_pp=100*(z$mismatch-z$repeat_mean))
  }))
  rates <- do.call(rbind,lapply(seq_len(nrow(scenarios)),function(i) {
    a <- scenarios[i,]
    p <- profiles[[a$id]]$joint
    if(a$control) p <- null_bands(p)
    seed <- 9200000L+i
    set.seed(seed,"Mersenne-Twister","Inversion","Rejection")
    x <- rmultinom(R,a$n,p)
    q <- stuart_maxwell(x)
    good <- is.finite(q)
    # Verify the statistic off the diagonal as well as under equal margins.
    for(k in head(which(good),12L)) {
      expected <- DescTools::StuartMaxwellTest(matrix(x[,k],3))
      stopifnot(abs(q[k]-expected$statistic)<1e-8,expected$parameter==2)
    }
    k <- sum(good & q>qchisq(.95,2))
    ci <- binom.test(k,R,conf.level=1-2*tail_prob)$conf.int
    upper <- binom.test(k+sum(!good),R,conf.level=1-2*tail_prob)$conf.int[2]
    data.frame(design[a$id,],n=a$n,control=a$control,seed,reps=R,invalid=sum(!good),
      reject=k,rate=k/R,low=ci[1],high=ci[2],worst=(k+sum(!good))/R,worst_upper=upper,row.names=NULL)
  }))
  stopifnot(nrow(rates)==36L,sum(rates$reps)==1179648L,!anyDuplicated(rates$seed),
    all(is.na(stuart_maxwell(matrix(0,9,1)))))
  write.csv(pop,file.path(out,"parallel_populations.csv"),row.names=FALSE)
  write.csv(rates,file.path(out,"parallel_homogeneity.csv"),row.names=FALSE)
  print(pop,digits=4)
  print(subset(rates,!control),digits=4)
  print(range(subset(rates,control)$rate))
  print(sum(rates$invalid))
}
