# Repeat whole searches from cell outcome probabilities. Counts are sufficient
# for screening, confirmation, selection and the valid-fit gate.
source("validation/range_reference.R")
B <- 200000L
budgets <- data.frame(screen=c(128L,200L,512L,2048L), verify=c(2048L,2000L,8192L,32768L))
goals <- names(inputs)
levels_test <- list(planned=c(.025,.025), nominal=c(.05,.04))
types <- c(power="difference", error="equivalence", validity="both",
           edge="difference", none="difference", close="both")
cases <- c(types, setNames(rep(goals, 2), as.vector(outer(goals,names(levels_test),paste,sep="_"))))
jobs <- expand.grid(budget=seq_len(nrow(budgets)), case=names(cases), stringsAsFactors=FALSE)
jobs$goal <- unname(cases[jobs$case])
jobs$seed <- 10630000L + seq_len(nrow(jobs))
K <- nrow(alloc)

skeleton <- function(goal) {
  a <- inputs[[goal]]$scenarios
  data.frame(id=rep(seq_len(K),each=nrow(a)),a[rep(seq_len(nrow(a)),K), ],row.names=NULL)
}

# Synthetic events respect P(success or valid non-error) <= P(valid).
known <- function(case) {
  x <- skeleton(types[[case]])
  x$v <- 1
  t <- x$role == "target"
  x$good <- ifelse(t,.94,.975)
  first <- t & !duplicated(x$id)
  x$good[first] <- switch(case,
    power=c(.799,.801,.83,.86,.93), edge=c(.80,.801,.81,.82,.84),
    none=rep(.799,K), close=c(.799,.82,.825,.83,.90),
    c(.91,.825,.835,.86,.93))
  if (case == "error") x$good[x$id==1 & x$truth_pp == -5] <- .9499
  if (case == "validity") x$v[1] <- .9899
  x$ref_status <- ifelse(x$good < ifelse(t,.8,.95) | x$v < .99,"fail","pass")
  x
}

reference_models <- function(bank) {
  stopifnot(identical(bank$meta, meta))
  draws <- lapply(split(bank$results,blocks),function(z) do.call(rbind,lapply(z,"[[","draws")))
  stopifnot(all(vapply(draws,nrow,0L) == cells$n))
  n_checks <- length(levels_test) * K * sum(vapply(inputs,function(z)nrow(z$scenarios),0L))
  out <- list()
  for (level in names(levels_test)) for (goal in goals) {
    s <- inputs[[goal]]$settings
    x <- skeleton(goal)
    alpha <- levels_test[[level]]
    counts <- lapply(seq_len(nrow(x)),function(i) {
      ix <- which(cells$id == x$id[i] & cells$truth_pp == x$truth_pp[i])
      stopifnot(length(ix)==1)
      inside("range_counts")(draws[[ix]],alpha[1],alpha[2],s$margin_pp)
    })
    # One family across all reference rows, including both test-level choices.
    s$mc_conf_level <- 1 - .05 * nrow(x) / n_checks
    r <- inside("range_decisions")(cbind(x,do.call(rbind,counts)),s,TRUE)
    r$ref_status <- r$status
    r$good <- ifelse(r$role=="target",r$rate,1-r$rate)
    r$v <- r$valid_rate
    out[[paste(goal,level,sep="_")]] <- r
  }
  out
}

# The minimum good count is common to all targets, with a separate
# complementary count for controls. Package bounds decide inclusivity.
cutoffs <- function(n, rows=0) {
  p <- c(target=.80,control=.95,valid=.99)
  if (rows<0) return(ceiling(p*n))
  tail <- if (rows==0) .025 else .05/(4*rows)
  vapply(p,function(t) {
    k <- as.integer(qbinom(if (rows==0) tail else 1-tail,n,t) + (rows>0))
    f <- inside("range_bounds")(k + c(-1,0),rep(n,2),tail)
    bound <- if (rows==0) f$hi else f$lo
    stopifnot(bound[1]<t,bound[2]>=t)
    k
  }, 0L)
}
limits <- function(b,m) {
  list(screen=cutoffs(b$screen),
       bound=t(vapply(seq_len(K),function(k)cutoffs(b$verify,k*m),numeric(3))),
       point=cutoffs(b$verify,-1))
}

# Draw invalid fits first, then good outcomes among the remaining fits.
# Each column is a new independent truth. Retain only the minima that
# determine whether every criterion in this candidate is met.
simulate_counts <- function(x,n,N) {
  target <- control <- valid <- rep.int(n,N)
  for (i in seq_len(nrow(x))) {
    nv <- if (x$v[i]==1) n else rbinom(N,n,x$v[i])
    k <- if (x$v[i]==0) rep.int(0L,N) else rbinom(N,nv,min(1,x$good[i]/x$v[i]))
    valid <- pmin.int(valid,nv)
    if (x$role[i]=="target") target <- pmin.int(target,k) else control <- pmin.int(control,k)
  }
  cbind(target,control,valid)
}

search <- function(x,b,cut) {
  ok <- matrix(FALSE, B, K)
  for (i in seq_len(K)) {
    y <- simulate_counts(x[x$id==i,],b$screen,B)
    ok[,i] <- y[,1]>=cut$screen[1] & y[,2]>=cut$screen[2] & y[,3]>=cut$screen[3]
  }
  survivors <- rowSums(ok)
  bound <- point <- integer(B)
  for (i in seq_len(K)) {
    idx <- which(ok[,i])
    if (!length(idx)) next
    y <- simulate_counts(x[x$id==i,],b$verify,length(idx))
    pass <- rowSums(y >= cut$bound[survivors[idx],,drop=FALSE]) == 3L
    hit <- y[,1]>=cut$point[1] & y[,2]>=cut$point[2] & y[,3]>=cut$point[3]
    stopifnot(!any(pass & !hit))
    bound[idx[pass & bound[idx]==0]] <- i
    point[idx[hit & point[idx]==0]] <- i
  }
  list(checked=bound,point=point,kept=tabulate(survivors+1L,K+1L))
}

# Independent finite sum over all 32 possible survivor sets.
# Conditional on invalid count, a binomial upper tail gives the chance
# of meeting the success or control requirement.
exact_pass <- function(x,n,cut) {
  cell <- vapply(seq_len(nrow(x)),function(i) {
    v <- x$v[i]
    if (v == 0) return(0)
    bad <- if (v==1) 0 else 0:(n-cut[3])
    needed <- cut[if (x$role[i]=="target") 1 else 2]
    sum(dbinom(bad,n,1-v)*pbinom(needed-1,n-bad,min(1,x$good[i]/v),lower.tail=FALSE))
  },numeric(1))
  unname(tapply(cell,x$id,prod))
}
exact_choice <- function(x,b,cut,checked) {
  screen <- exact_pass(x,b$screen,cut$screen)
  pass <- t(vapply(seq_len(K),function(k) exact_pass(x,b$verify,
    if (checked) cut$bound[k,] else cut$point),numeric(K)))
  w <- numeric(K+1L)
  for (mask in 0:(2^K-1)) {
    keep <- as.logical(intToBits(mask)[seq_len(K)])
    probability <- prod(ifelse(keep,screen,1-screen))
    if (probability==0) next
    k <- sum(keep)
    a <- if (k) keep * pass[k,] else numeric(K)
    missed <- cumprod(1-a)
    w <- w + probability*c(missed[K],a*c(1,missed[-K]))
  }
  stopifnot(abs(sum(w)-1)<1e-10)
  w
}

# Non-overlapping pairs of identically distributed searches. No-selection is
# category 0 and never counts as a reproducible allocation.
selection_metrics <- function(choice,x,expected) {
  half <- B/2
  left <- choice[seq_len(half)]
  right <- choice[half+seq_len(half)]
  both <- left>0 & right>0
  tab <- tabulate(choice+1L,K+1L)
  pair <- matrix(tabulate(left+1L+(K+1L)*right,(K+1L)^2),nrow=K+1L)
  status <- vapply(split(x,x$id),function(z) {
    if (any(z$ref_status=="fail")) "fail" else
      if (all(z$ref_status=="pass")) "pass" else "indeterminate"
  },"")
  # "Feasible" in the plug-in simulation means feasible for the fixed
  # input probabilities. Reference status is retained independently.
  feasible <- vapply(split(x,x$id),function(z)
    all(z$v>=.99 & z$good >= ifelse(z$role=="target",.8,.95)),logical(1))
  false <- which(!feasible)
  best <- which(feasible)[1]
  true_min <- if (is.na(best)) integer(0) else
    which(with(alloc,n_subj*n_item == n_subj[best]*n_item[best]) & feasible)
  n_selected <- sum(choice>0)
  n_false <- sum(choice %in% false)
  same <- sum(both & left==right)
  none <- sum(left==0 & right==0)
  e_selected <- sum(expected[-1])
  e_false <- sum(expected[1+false])
  e_same <- sum(expected[-1]^2)
  metric <- function(key,k,n,p) {
    ci <- if (n>0) binom.test(k,n)$conf.int else c(NA,NA)
    data.frame(metric=key,events=k,total=n,estimate=if (n) k/n else NA_real_,
               lo=ci[1],hi=ci[2],exact=if (is.nan(p)) NA_real_ else p)
  }
  metrics <- rbind(
    metric("no_selection",tab[1],B,expected[1]),
    metric("false_all",n_false,B,e_false),
    metric("false_selected",n_false,n_selected,e_false/e_selected),
    metric("first_feasible",sum(choice %in% best),B,if (is.na(best)) 0 else expected[best+1]),
    metric("minimum_trials",sum(choice %in% true_min),B,sum(expected[1+true_min])),
    metric("both_selected",sum(both),half,e_selected^2),
    metric("same_all",same,half,e_same),
    metric("both_none",none,half,expected[1]^2),
    metric("same_including_none",same+none,half,e_same+expected[1]^2),
    metric("same_selected",same,sum(both),e_same/e_selected^2),
    metric("reference_fail",sum(tab[-1][status=="fail"]),B,sum(expected[-1][status=="fail"])),
    metric("reference_unclear",sum(tab[-1][status=="indeterminate"]),B,
           sum(expected[-1][status=="indeterminate"])))
  choices <- data.frame(id=0:K,count=tab,prob=tab/B,exact=expected,
    feasible=c(NA,feasible),reference=c("none",status))
  list(metrics=metrics,choices=choices,pairs=pair)
}

run_job <- function(i,models) {
  job <- jobs[i,]
  b <- budgets[job$budget,]
  x <- models[[job$case]]
  stopifnot(all(x$good>=0 & x$good<=x$v+1e-12 & x$v<=1))
  cut <- limits(b,nrow(x)/K)
  set.seed(job$seed, kind="L'Ecuyer-CMRG")
  draws <- search(x,b,cut)
  out <- lapply(c("checked","point"),function(mode) {
    w <- exact_choice(x,b,cut,mode=="checked")
    selected <- selection_metrics(draws[[mode]],x,w)
    gap <- abs(w*B - selected$choices$count)
    stopifnot(all(gap < 7*sqrt(w*(1-w)*B)+8))
    label <- cbind(job,b,rule=mode)
    selected$metrics <- data.frame(label[rep(1,nrow(selected$metrics)),],selected$metrics,row.names=NULL)
    selected$choices <- data.frame(label[rep(1,K+1),],selected$choices,row.names=NULL)
    selected
  })
  names(out) <- c("checked","point")
  out$survivors <- draws$kept
  out$paired <- matrix(tabulate(draws$checked+1L+(K+1L)*draws$point,(K+1L)^2),nrow=K+1L)
  out
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stage <- match.arg(args[1],c("known","glmm","collect"))
  path <- args[2]
  stopifnot(dir.exists(path))
  models <- setNames(lapply(names(types),known),names(types))
  if (stage!="known") models <- c(models,reference_models(readRDS("validation/range_reference.rds")))
  files <- file.path(path,sprintf("search_%02d.rds",seq_len(nrow(jobs))))
  signature <- list(settings=meta,script=tools::md5sum("validation/range_selection.R"),B=B)
  read_job <- function(i) {
    z <- readRDS(files[i])
    stopifnot(identical(z$signature,signature),identical(z$job,jobs[i,]),
              identical(z$input,models[[jobs$case[i]]]))
    z$result
  }
  if (stage!="collect") {
    for (i in which((jobs$case %in% names(types)) == (stage=="known"))) {
      if (file.exists(files[i])) { read_job(i); next }
      message(Sys.time()," ",i," ",jobs$case[i]," ",jobs$budget[i])
      ans <- run_job(i,models)
      tmp <- paste0(files[i],".partial")
      saveRDS(list(signature=signature,job=jobs[i,],input=models[[jobs$case[i]]],result=ans),tmp)
      stopifnot(file.rename(tmp,files[i]))
    }
  } else {
    results <- lapply(seq_len(nrow(jobs)),read_job)
    combine <- function(name) do.call(rbind,lapply(results,function(z)
      rbind(z$checked[[name]],z$point[[name]])))
    write.csv(combine("metrics"),"validation/range_stability.csv",row.names=FALSE)
    write.csv(combine("choices"),"validation/range_choices.csv",row.names=FALSE)
    saveRDS(list(signature=signature,inputs=models,jobs=jobs,results=results),
            "validation/range_selection.rds")
    message(nrow(jobs)*B," two-stage searches, paired decision rules.")
  }
}
