# Reconstruct results without re-running the search simulation.
source("validation/range_selection.R")
archive <- readRDS("validation/range_selection.rds")
bank <- readRDS("validation/range_reference.rds")
stopifnot(identical(bank$meta,meta), identical(archive$signature$settings,meta),
          identical(archive$signature$script,tools::md5sum("validation/range_selection.R")),
          identical(archive$jobs,jobs), length(bank$results)==length(blocks))

# Replay the first pair of fits from each of the 85 independent cells.
for (j in seq_len(nrow(cells))) {
  i <- match(j,blocks)
  a <- cells[j,]
  ev <- inside("evaluate_design_point")(specs[[a$j]], a$n_subj,a$n_item,nsim=2,
          stream_seeds=inside("derive_rep_substreams")(streams[[i]],2),keep_estimates=TRUE)
  stopifnot(identical(attr(ev,"estimates"),bank$results[[i]]$draws[1:2,]))
}
message("Reproduced two fresh fits per reference cell.")

# Use p values instead of interval containment, matching signed truths.
for (nm in setdiff(names(cases),names(types))) {
  x <- archive$inputs[[nm]]
  goal <- cases[[nm]]
  s <- inputs[[goal]]$settings
  lev <- if (endsWith(nm,"planned")) levels_test$planned else levels_test$nominal
  for(i in seq_len(nrow(x))) {
    j <- which(cells$id==x$id[i] & cells$truth_pp==x$truth_pp[i])
    z <- do.call(rbind,lapply(bank$results[blocks==j],"[[","draws"))
    e <- z$estimate[z$valid]
    se <- z$std_error[z$valid]
    diff <- 2*pnorm(-abs(e/se)) < lev[1]
    eq <- if (!is.null(s$margin_pp))
      pmax(pnorm((-s$margin_pp-e)/se),pnorm((e-s$margin_pp)/se)) < lev[2]
    event <- switch(x$role[i],target=switch(goal,difference=diff,equivalence=eq,both=diff & eq),
                    false_positive=diff,false_equivalence=eq)
    stopifnot(x$nsim[i]==nrow(z),x$n_valid[i]==length(e),x$events[i]==sum(event))
    control <- x$role[i]!="target"
    k <- sum(event) + control * sum(!z$valid)
    ci <- binom.test(k,nrow(z),conf.level=1-.05/(2*230))$conf.int
    vv <- binom.test(length(e),nrow(z),conf.level=1-.05/(2*230))$conf.int
    stopifnot(k==x$count[i], max(abs(c(ci,vv)-c(x$lo[i],x$hi[i],x$valid_lo[i],x$valid_hi[i])))<1e-10)
  }
}

# Check the optimized count gates on both adjacent integers directly
# against package decisions, including the complementary error count.
for (m in c(4L,9L,10L)) for (b in seq_len(nrow(budgets))) {
  lim <- limits(budgets[b,],m)
  for (k in 0:K) {
    n <- if (k==0) budgets$screen[b] else budgets$verify[b]
    a <- if (k==0) lim$screen else lim$bound[k,]
    for (j in 1:3) {
      x <- data.frame(role=rep(if (j==2) "false_positive" else "target",m*max(1,k)),
                      nsim=n,n_valid=n,n_difference=n,n_equivalent=n,n_both=n)
      if (j==1) x$n_difference[1:2] <- a[j]+c(-1,0)
      if (j==2) x$n_difference[] <- c(n-a[j]+c(1,0),rep(0,nrow(x)-2))
      if (j==3) x$n_valid[1:2] <- x$n_difference[1:2] <- a[j]+c(-1,0)
      s <- inputs$difference$settings
      d <- inside("range_decisions")(x,s,k>0)$status[1:2]
      stopifnot(identical(if (k==0) d!="fail" else d=="pass",c(FALSE,TRUE)))
    }
  }
}
message("Checked references and integer gates for all budgets and survivor counts.")

metrics <- read.csv("validation/range_stability.csv")
choices <- read.csv("validation/range_choices.csv")
stopifnot(nrow(metrics)==nrow(jobs)*24,nrow(choices)==nrow(jobs)*2*(K+1))
for (i in seq_len(nrow(jobs))) {
  job <- jobs[i,]
  z <- archive$results[[i]]
  stopifnot(sum(z$survivors)==B, sum(z$paired)==B, sum(z$paired[upper.tri(z$paired) &
            row(z$paired)>1])==0)
  for (mode in c("checked","point")) {
    y <- z[[mode]]
    q <- y$choices
    a <- y$metrics
    h <- y$pairs
    freq <- if (mode=="checked") rowSums(z$paired) else colSums(z$paired)
    stopifnot(all(freq==q$count),all(rowSums(h)+colSums(h)==freq),
              sum(h)==B/2,abs(sum(q$exact)-1)<1e-9,
              sum(diag(h)[-1])==a$events[a$metric=="same_selected"],
              sum(h[-1,-1])==a$total[a$metric=="same_selected"],
              sum(freq[-1][!q$feasible[-1]])==a$events[a$metric=="false_all"])
    for (dat in list(q,a)) {
      out <- if ("id" %in% names(dat)) choices else metrics
      rows <- out[out$seed==job$seed & out$rule==mode,]
      stopifnot(isTRUE(all.equal(dat,rows,check.attributes=FALSE,tolerance=1e-10)))
    }
    # Bonferroni simultaneous check against the finite sum, including rare
    # conditional events. Skip only a zero observed denominator.
    for (j in which(a$total>0)) {
      ci <- binom.test(a$events[j],a$total[j],conf.level=1-.01/nrow(metrics))$conf.int
      stopifnot(a$exact[j]>=ci[1]-1e-10,a$exact[j]<=ci[2]+1e-10)
    }
  }
}
message("Verified ",sum(choices$count[choices$rule=="checked"])," searches and their paired comparisons.")

# Independent analysis of the six public API searches.
replay <- readRDS("validation/range_replay.rds")
stopifnot(length(replay$results)==6L,identical(replay$settings$meta,meta),
          identical(replay$settings$code,tools::md5sum("validation/range_replay.R")))
starts <- streams
total <- 0
for (i in seq_along(replay$results)) {
  p <- replay$results[[i]]
  run <- replay$settings$runs[i,]
  s <- p$settings
  a <- summary(p)
  stopifnot(s$goal==run$goal,s$seed==run$seed,identical(p$scenarios,inputs[[s$goal]]$scenarios))
  stopifnot(all(a$n_subj==alloc$n_subj),all(a$n_item==alloc$n_item),s$nsim==128,
            s$nsim_verify==2048, s$alpha==.025,s$equivalence_alpha==.025)
  for (stage in 1:2) {
    x <- if(stage==1) p$screen else p$verification
    ids <- if(stage==1) seq_len(K) else survivors
    stopifnot(identical(unique(x$id),ids))
    m <- nrow(p$scenarios)
    idx <- (x$id-1L)*m+match(x$truth_pp,p$scenarios$truth_pp)
    starts <- c(starts,inside("allocate_stage_point_streams")(s$seed,stage,idx,m*K))
    total <- total + sum(x$nsim)
    lim <- if(stage==1) .95 else 1-.05/(2*nrow(x))
    target <- x$role=="target"
    count <- ifelse(target,switch(s$goal,difference=x$n_difference,equivalence=x$n_equivalent,both=x$n_both),
                ifelse(x$truth_pp==0,x$n_difference,x$n_equivalent)+x$nsim-x$n_valid)
    ci <- function(k) t(vapply(k,function(y)as.numeric(binom.test(y,x$nsim[1],conf.level=lim)$conf.int),numeric(2)))
    b <- ci(count)
    v <- ci(x$n_valid)
    pass <- v[,1]>=.99 & ifelse(target,b[,1]>=.8,b[,2]<=.05)
    fail <- v[,2]<.99 | ifelse(target,b[,2]<.8,b[,1]>.05)
    stopifnot(all(x$status==ifelse(pass,"pass",ifelse(fail,"fail","indeterminate"))))
    if(stage==1) survivors <- setdiff(seq_len(K),x$id[fail])
    if(stage==2) {
      good <- setdiff(survivors,x$id[!pass])
      stopifnot(identical(which(a$status=="confirmed"),good))
      if (!length(good)) stopifnot(is.null(p$optimal)) else {
        ord <- with(a[good,],order(n_subj*n_item,n_item,n_subj))
        stopifnot(identical(p$optimal,a[good[ord[1]],,drop=FALSE]))
      }
    }
  }
}
stopifnot(!anyDuplicated(vapply(starts,paste,"",collapse=",")))
message("Verified all public searches with ",total," fits and ",length(starts)," distinct GLMM stream starts.")
