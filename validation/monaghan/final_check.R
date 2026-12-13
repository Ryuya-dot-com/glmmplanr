# Independent comparison for a fixed subset of published-effect simulations.
# Group identical repeated trials as binomial counts for lme4.
source("validation/monaghan/final_block.R")
library(lme4)
fit_grouped <- function(a,i) {
  s <- schedule5(a$n,a$j)
  seed <- a$first+i-1L
  y <- sample5(s,reported,variances,seed)
  id <- (s$id-1L)*a$j+s$item
  first <- !duplicated(id)
  d <- data.frame(person=s$id[first],item=s$item[first],two=s$X[first,2],
                  local=s$X[first,3],lang=s$X[first,4],
                  ok=tabulate(id[y==1],a$n*a$j),total=tabulate(id,a$n*a$j))
  stopifnot(nrow(d)==a$n*a$j,sum(d$ok)==sum(y),all(d$total==8L-4L*d$two))
  notes <- character()
  model <- withCallingHandlers(glmer(cbind(ok,total-ok)~two+local+lang+(1|person)+(1|item),
    family=binomial(),data=d,control=glmerControl(optimizer="nloptwrap",calc.derivs=FALSE,
      optCtrl=list(maxeval=50000,xtol_abs=1e-7,ftol_abs=1e-7))),warning=function(w) {
        notes <<- c(notes,conditionMessage(w))
        invokeRestart("muffleWarning")
      })
  b <- fixef(model)
  var <- vapply(VarCorr(model),function(z) z[1,1],0.)
  # Calculate marginal effects directly by standardizing over the original trial mix.
  integrate_effect <- function(x) integrate(function(z) plogis(x+sqrt(sum(var))*z)*dnorm(z),
                                            -Inf,Inf,rel.tol=1e-10)$value
  p <- array(vapply(drop(design$X_cells%*%b),integrate_effect,0.),c(2,2,2))
  pp <- 100*c(sum((p[,,2]-p[,,1])*matrix(c(22,18,16,24),2,2)/80),
              sum((p[,2,]-p[,1,])*outer(c(38,42)/80,c(.4,.6))),
              sum((p[2,,]-p[1,,])*outer(c(.5,.5),c(.4,.6))))
  data.frame(seed,term=terms5,beta=unname(b[-1]),se=unname(sqrt(diag(vcov(model)))[-1]),
    pp,converged=model@optinfo$conv$opt==0,singular=isSingular(model),
    warning=paste(notes,collapse=" / "))
}
if(sys.nframe()==0L) {
  path <- commandArgs(TRUE)[1]
  draws <- parallel::mclapply(1:6,function(k) {
    a <- grid5[k,]
    stopifnot(a$world=="published",a$block==1L)
    do.call(rbind,lapply(1:8,function(i) fit_grouped(a,i)))
  },mc.cores=if(.Platform$OS.type=="windows") 1L else 3L,mc.set.seed=FALSE)
  stopifnot(all(vapply(draws,is.data.frame,TRUE)))
  x <- do.call(rbind,draws)
  write.csv(x,file.path(path,"final_check.csv"),row.names=FALSE)
  print(table(x$converged,x$singular))
  print(sessionInfo())
}
