# Prospective simulations conditional on Table 5, with the original repeated counts.
library(glmmplanr)
tab5 <- subset(read.csv("inst/extdata/monaghan.csv"),table=="5")
stopifnot(identical(tab5$term[1:6],c("(Intercept)","mapping_oneortwotwo",
  "local_globallocal","bilingual_monolingual","participant","Word")),
  all(tab5$trials==6400),all(round(tab5$refit[1:6],2)==tab5$reported[1:6]))
reported <- log(tab5$reported[1:4])
variances <- tab5$reported[5:6]
terms5 <- c("mapping","local","language")
design <- design_crossed(list(mapping=c("one","two"),presentation=c("global","local"),
  language=c("bilingual","monolingual")),contrast="treatment")
cells <- with(design$cells,data.frame(two=as.integer(mapping=="two"),
  local=as.integer(presentation=="local"),lang=1L+as.integer(language=="monolingual")))
design$X_cells <- cbind(1,as.matrix(cells))
group <- with(cells,1L+2L*local+(lang-1L))
joint <- c(22,18,16,24)[group]/80
mix <- c(.4,.6)[1+cells$two]
weights <- with(cells,cbind(mapping=(2*two-1)*joint,
  local=(2*local-1)*mix*c(38,42)[lang]/80,language=(2*lang-3)*mix*.5))
stopifnot(all(abs(colSums(weights))<1e-12),all(abs(colSums(abs(weights))-2)<1e-12))
marginal <- function(beta,v=variances) {
  q <- glmmplanr:::gh_quad_1d(65L)
  p <- drop(plogis(outer(drop(design$X_cells%*%beta),sqrt(sum(v))*q$nodes,"+"))%*%q$weights)
  drop(crossprod(weights,p))*100
}
schedule5 <- function(n,j) {
  stopifnot(n%%80==0,j%%4==0)
  two <- as.integer(seq_len(j)>j/4)
  word <- rep(seq_len(j),ifelse(two==0,8L,4L))
  id <- rep(seq_len(n),each=length(word))
  item <- rep(word,n)
  lang <- rep(c(1L,2L,1L,2L),c(22,18,16,24)*n/80)
  local <- as.integer(id>n/2)
  X <- cbind(1,two[item],local,lang[id])
  stopifnot(nrow(X)==5*n*j,qr(X)$rank==4L,sum(X[,2])==3*n*j)
  list(n=n,j=j,X=X,id=id,item=item,Z=matrix(1,nrow(X),1L),empty=matrix(0,nrow(X),0L))
}
sample5 <- function(s,beta,v,seed) {
  set.seed(seed,"Mersenne-Twister","Inversion","Rejection")
  u <- rnorm(s$n,sd=sqrt(v[1]))
  w <- rnorm(s$j,sd=sqrt(v[2]))
  rbinom(nrow(s$X),1L,plogis(drop(s$X%*%beta)+u[s$id]+w[s$item]))
}
fit5 <- function(s,y) {
  f <- glmmplanr:::run_cpp_glmm_core(y,s$X,s$id-1L,s$Z,s$n,s$item-1L,s$Z,s$j,
    integer(),s$empty,0L,0,0L,FALSE,list(lkj_eta=2,prior_beta_sd=5,prior_tau_sd=2),FALSE,2L)
  vals <- matrix(NA_real_,3L,4L,dimnames=list(terms5,c("logOR","log_se","pp","pp_se")))
  if(isTRUE(f$converged)) {
    vals[,1] <- f$beta_full[-1]
    vals[,2] <- sqrt(diag(f$vcov_full)[-1])
    for(k in 1:3) {
      a <- glmmplanr:::estimate_prob_effect_delta(f$beta_full,f$vcov_full,
        f$Sigma_subj,f$Sigma_item,NULL,design,0,unname(weights[,k]),"marginal",
        "intercept_only",65L,f$var_log_tau_subj,f$var_log_tau_item,NULL,f$J_beta_theta)
      vals[k,3:4] <- 100*c(a$est,a$se)
    }
  }
  list(values=vals,status=if(isTRUE(f$converged)) "ok" else paste(f$status,f$error_reason),
       singular=isTRUE(f$singular))
}

# Keep the average trial accuracy constant in the sensitivity conditions.
moments5 <- function(b) {
  q <- glmmplanr:::gh_quad_1d(65L)
  p <- plogis(outer(drop(design$X_cells%*%b),sqrt(sum(variances))*q$nodes,"+"))
  c(sum(joint*mix*drop(p%*%q$weights))*100,unname(marginal(b)))
}
calibrate5 <- function(target) {
  b <- reported
  for(i in 1:16) {
    g <- moments5(b)
    if(max(abs(g-target))<1e-10) break
    gradient <- apply(diag(4)*1e-5,1,function(d) (moments5(b+d)-g)/1e-5)
    b <- b+drop(solve(gradient,target-g))
  }
  stopifnot(max(abs(moments5(b)-target))<1e-7)
  b
}
average5 <- moments5(reported)[1]
half5 <- reported/2
half5[1] <- uniroot(function(a) moments5(c(a,half5[-1]))[1]-average5,c(-8,8),tol=1e-11)$root
worlds <- list(published=reported,half=half5,null=calibrate5(c(average5,0,0,0)),
               edge=calibrate5(c(average5,-5,-5,5)),reverse=calibrate5(c(average5,5,5,-5)))
sizes5 <- data.frame(n=c(80L,80L,160L,320L,320L,1280L),j=c(16L,64L,32L,16L,64L,16L))
grid5 <- expand.grid(size=seq_len(nrow(sizes5)),world=names(worlds),block=1:16,stringsAsFactors=FALSE)
grid5 <- subset(grid5,world!="half" | block<=8L)
grid5 <- cbind(grid5,sizes5[grid5$size,])
rownames(grid5) <- NULL
grid5$first <- 7510000L+128L*(seq_len(nrow(grid5))-1L)
one5 <- function(a) {
  s <- schedule5(a$n,a$j)
  beta <- worlds[[a$world]]
  res <- array(NA_real_,c(3L,4L,128L),dimnames=list(terms5,c("logOR","log_se","pp","pp_se"),NULL))
  status <- character(128L)
  singular <- logical(128L)
  for(i in 1:128) {
    y <- sample5(s,beta,variances,a$first+i-1L)
    f <- fit5(s,y)
    res[,,i] <- f$values
    status[i] <- f$status
    singular[i] <- f$singular
  }
  list(arm=a,fit=res,status=status,singular=singular)
}
if(sys.nframe()==0L) {
  path <- commandArgs(TRUE)[1]
  folder <- file.path(path,"final_blocks")
  if(!dir.exists(folder)) dir.create(folder,recursive=TRUE)
  version <- list(grid=grid5,worlds=worlds,table=tab5,weights=weights,R=R.version.string,
    package=as.character(packageVersion("glmmplanr")),code=tools::md5sum("validation/monaghan/final_block.R"))
  stamp <- file.path(folder,"settings.rds")
  if(file.exists(stamp)) stopifnot(identical(readRDS(stamp),version)) else saveRDS(version,stamp)
  files <- file.path(folder,sprintf("%03d.rds",seq_along(grid5$size)))
  run <- function(i) {
    if(!file.exists(files[i])) {
      x <- one5(grid5[i,])
      tmp <- paste0(files[i],".part")
      saveRDS(x,tmp)
      stopifnot(file.rename(tmp,files[i]))
      cat(format(Sys.time(),"%T"),i,"/",length(files),"failed",sum(x$status!="ok"),"\n")
    }
    TRUE
  }
  cores <- if(.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("STUDY_CORES","8"))
  done <- parallel::mclapply(seq_along(files),run,mc.cores=cores,mc.set.seed=FALSE,mc.preschedule=FALSE)
  stopifnot(all(vapply(done,isTRUE,TRUE)))
  saveRDS(list(settings=version,blocks=lapply(files,readRDS)),file.path(path,"final_block.rds"))
  cat(length(files)*128L,"studies saved\n")
}
