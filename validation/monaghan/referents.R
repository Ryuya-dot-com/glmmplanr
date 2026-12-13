# Diagnostic for the label contrast in the final block. Run from the package root.
source("validation/monaghan/final_controls.R")
stopifnot(getRversion()>="4.6.0")
# Four allocations, including three with 25,600 trials. The second name of
# each double-labelled referent immediately follows its first in this simulation.
plans <- sizes5[c(1,2,3,4),]
plans$single <- plans$j/4L
plans$dual <- 3L*plans$j/8L
plans$objects <- plans$single+plans$dual
stopifnot(all(8*plans$objects==5*plans$j),all(5*plans$n[-1]*plans$j[-1]==25600))
label_beta <- function(effect) {
  z <- reported
  z[2] <- z[2]*effect
  z
}
# Use two equal tails, including any ties, at .04. No reuse of the second
# word or extra trials for testing. This is not a test of equivalence.
object_p <- function(scores,k) {
  stats::wilcox.test(scores[seq_len(k)],scores[-seq_len(k)],exact=TRUE,
                     alternative="two.sided",correct=FALSE)$p.value
}
keep_trials <- function(s) {
  k <- s$j/4L
  first <- c(seq_len(k),seq(k+1L,s$j,by=2L))
  keep <- which(s$item %in% first & (seq_along(s$item)-1L)%%8L<4L)
  stopifnot(all(s$item[keep]==rep(rep(first,each=4L),s$n)))
  keep
}
scores_from_trials <- function(y,keep,n,m) {
  colSums(matrix(colSums(matrix(y[keep],n,byrow=TRUE)),4L,m))
}
# Maintain each word's N(0,.27) marginal. Correlate only within doubletons.
shared_sample <- function(s,beta,seed,rho=.5) {
  set.seed(seed,"Mersenne-Twister","Inversion","Rejection")
  u <- rnorm(s$n,sd=sqrt(variances[1]))
  w <- rnorm(s$j,sd=sqrt(variances[2]))
  first <- seq(s$j/4L+1L,s$j,by=2L)
  w[first+1L] <- rho*w[first]+sqrt(1-rho^2)*w[first+1L]
  rbinom(length(s$id),1L,plogis(drop(s$X%*%beta)+u[s$id]+w[s$item]))
}
# Reuse earlier fits for published effects and the three focal controls.
diagnostics <- expand.grid(plan=1:4,effect=c(0,1),rho=c(0,.5),block=1:16)
diagnostics$first <- 8100000L+128L*(seq_len(nrow(diagnostics))-1L)
diagnostics$archive <- "new"
for(i in seq_len(nrow(diagnostics))) {
  a <- diagnostics[i,]
  if(a$rho!=0) next
  if(a$effect==1) {
    key <- which(grid5$world=="published" & grid5$size==a$plan & grid5$block==a$block)
    diagnostics$archive[i] <- "main"
    diagnostics$first[i] <- grid5$first[key]
  } else if(a$plan!=3) {
    key <- which(control_grid$term=="mapping" & control_grid$delta==0 &
                 control_grid$size==a$plan & control_grid$block==a$block)
    diagnostics$archive[i] <- "control"
    diagnostics$first[i] <- control_grid$first[key]
  }
}
# One selected name per referent makes the retained distribution invariant to
# the unused second name's correlation. Generate the retained counts directly.
confirm <- expand.grid(plan=1:4,effect=c(0,1,.5),block=1:32)
confirm$first <- 8700000L+1024L*(seq_len(nrow(confirm))-1L)
stopifnot(min(diagnostics$first[diagnostics$archive=="new"])>7630021L,
          min(diff(sort(diagnostics$first)))>=128L,
          max(diagnostics$first)+127L<min(confirm$first),all(diff(confirm$first)==1024L))

# Exact simultaneous binomial bounds on 12 rates, fixed before confirmation.
tail_mc <- .05/24
bounds <- function(k,n,tail=tail_mc)
  c(if(k==0) 0 else qbeta(tail,k,n-k+1),if(k==n) 1 else qbeta(1-tail,k+1,n-k))
stopifnot(max(abs(bounds(round(.05*32768),32768)-.05))<.005,
          max(abs(bounds(round(.80*32768),32768)-.80))<.01)

one_diagnostic <- function(a,main,control) {
  p <- plans[a$plan,]
  s <- schedule5(p$n,p$j)
  keep <- keep_trials(s)
  beta <- label_beta(a$effect)
  if(a$archive=="main") {
    block <- main$blocks[[match(a$first,grid5$first)]]
    stopifnot(identical(main$settings$worlds$published,beta),all(block$status=="ok"))
    fit <- t(block$fit[1,,])
  } else if(a$archive=="control") {
    block <- control$blocks[[match(a$first,control_grid$first)]]
    stopifnot(identical(block$beta,beta),all(block$valid))
    fit <- block$values
  }
  do.call(rbind,lapply(seq_len(128L),function(i) {
    seed <- a$first+i-1L
    y <- if(a$rho==0) sample5(s,beta,variances,seed) else shared_sample(s,beta,seed)
    scores <- scores_from_trials(y,keep,p$n,p$objects)
    if(a$archive=="new") {
      f <- fit5(s,y)
      b <- f$values[1,]
      status <- f$status
    } else {
      b <- fit[i,]
      status <- "ok"
    }
    data.frame(seed,estimate=b[1],se=b[2],status,p=object_p(scores,p$single),
               gap=100*(mean(scores[-seq_len(p$single)])-mean(scores[seq_len(p$single)]))/(4*p$n),
               row.names=NULL)
  }))
}
one_confirmation <- function(a) {
  p <- plans[a$plan,]
  beta <- label_beta(a$effect)
  lang <- rep(c(1,2,1,2),c(22,18,16,24)*p$n/80)
  fixed <- beta[1]+beta[3]*(seq_len(p$n)>p$n/2)+beta[4]*lang
  effect <- beta[2]*(seq_len(p$objects)>p$single)
  t(vapply(a$first+0:1023,function(seed) {
    set.seed(seed,"Mersenne-Twister","Inversion","Rejection")
    eta <- outer(fixed+rnorm(p$n,sd=sqrt(variances[1])),
                 effect+rnorm(p$objects,sd=sqrt(variances[2])),"+")
    scores <- colSums(matrix(rbinom(length(eta),4L,plogis(eta)),p$n))
    c(p=object_p(scores,p$single),
      gap=100*(mean(scores[-seq_len(p$single)])-mean(scores[seq_len(p$single)]))/(4*p$n))
  },c(p=0,gap=0)))
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stage <- match.arg(args[1],c("diagnostics","confirm"))
  out <- args[2]
  src <- if(length(args)>2L) args[3] else "validation/monaghan"
  if(stage=="diagnostics") {
    main <- readRDS(file.path(src,"final_block.rds"))
    control <- readRDS(file.path(src,"final_controls.rds"))
    stopifnot(identical(main$settings$code,tools::md5sum("validation/monaghan/final_block.R")),
      identical(main$settings$grid,grid5),identical(control$grid,control_grid))
  }
  arms <- if(stage=="diagnostics") diagnostics else confirm
  path <- file.path(out,paste0("referent_",stage))
  if(!dir.exists(path)) dir.create(path,recursive=TRUE)
  settings <- list(grid=arms,plans=plans,reported=reported,variances=variances,
    R=R.version.string,package=as.character(packageVersion("glmmplanr")),
    md5=tools::md5sum(paste0("validation/monaghan/",c("referents","final_block","final_controls"),".R")))
  stamp <- file.path(path,"settings.rds")
  if(file.exists(stamp)) stopifnot(identical(readRDS(stamp),settings)) else saveRDS(settings,stamp)
  files <- file.path(path,sprintf("%03d.rds",seq_len(nrow(arms))))
  run <- function(i) {
    if(file.exists(files[i])) return(TRUE)
    a <- arms[i,]
    z <- if(stage=="diagnostics") one_diagnostic(a,main,control) else one_confirmation(a)
    stopifnot(all(is.finite(z[,"p"])),all(z[,"p"]>=0 & z[,"p"]<=1))
    tmp <- paste0(files[i],".part")
    saveRDS(z,tmp)
    stopifnot(file.rename(tmp,files[i]))
    cat(format(Sys.time(),"%T"),i,"/",length(files),"\n")
    TRUE
  }
  cores <- if(.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("STUDY_CORES","8"))
  done <- parallel::mclapply(seq_along(files),run,mc.cores=cores,mc.preschedule=FALSE,mc.set.seed=FALSE)
  stopifnot(all(vapply(done,isTRUE,TRUE)))
  saveRDS(list(settings=settings,blocks=lapply(files,readRDS)),paste0(path,".rds"))
}
