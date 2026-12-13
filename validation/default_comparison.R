# Hold fitted studies fixed. Compare decisions for the five-point API grid.
source("validation/default_limits.R")
old <- readRDS("validation/range_reference.rds")
extra <- readRDS("validation/default_reference.rds")
stopifnot(identical(old$meta,meta),identical(extra$meta$previous,meta),
          identical(extra$meta$code,tools::md5sum("validation/default_reference.R")))
combine <- function(bank) {
  a <- bank$meta$cells
  key <- paste(a$id,a$truth_pp)[bank$meta$blocks]
  split(lapply(bank$results,"[[","draws"),key)
}
previous <- combine(old)
added <- combine(extra)
keys <- union(names(previous),names(added))
draws <- setNames(lapply(keys,function(k)do.call(rbind,c(previous[[k]],added[[k]]))),keys)
stopifnot(length(draws)==105L,sum(vapply(draws,nrow,0L))==839680)
scenarios <- lapply(inputs,function(p) {
  s <- p$settings
  inside("range_scenarios")(s$effect_range_pp,5L,s$goal,s$margin_pp)
})
stopifnot(all(vapply(scenarios,nrow,0L)==m))
# Baseline caps with all test levels, plus the current test levels at wider caps.
policies <- do.call(rbind,lapply(goals,function(g) {
  a <- if(g=="equivalence") NA_real_ else test_levels
  e <- if(g=="difference") NA_real_ else test_levels
  primary <- expand.grid(goal=g,alpha=a,eq_alpha=e,cap=.05,stringsAsFactors=FALSE)
  alt <- data.frame(goal=g,alpha=if (g=="equivalence") NA_real_ else .05,
                    eq_alpha=if(g=="difference") NA_real_ else .04,cap=controls[-1])
  rbind(primary,alt)
}))
policies$policy <- seq_len(nrow(policies))

score_policy <- function(j) {
  tab <- policies[j,]
  goal <- tab$goal
  u <- scenarios[[goal]]
  a <- if(is.na(tab$alpha)) .05 else tab$alpha
  e <- if(is.na(tab$eq_alpha)) .04 else tab$eq_alpha
  margin <- inputs[[goal]]$settings$margin_pp
  x <- data.frame(id=rep(1:K,each=nrow(u)),u[rep(1:nrow(u),K),],row.names=NULL)
  counts <- lapply(seq_len(nrow(x)),function(i) {
    d <- draws[[paste(x$id[i],x$truth_pp[i])]]
    z <- inside("range_counts")(d,a,e,margin)
    ok <- d$valid
    est <- d$estimate[ok]
    se <- d$std_error[ok]
    diff <- 2*pnorm(-abs(est/se)) < a
    stopifnot(sum(diff)==z$n_difference)
    if (!is.null(margin)) {
      eq <- pmax(pnorm((-est-margin)/se),pnorm((est-margin)/se)) < e
      stopifnot(sum(eq)==z$n_equivalent,sum(eq & diff)==z$n_both)
    }
    z
  })
  x <- cbind(x,do.call(rbind,counts))
  s <- inputs[[goal]]$settings
  s$max_error <- tab$cap
  # Protect every row across all policies, even when the same rate is reused.
  s$mc_conf_level <- 1 - .05 * nrow(x) / (K*sum(m[policies$goal]))
  x <- inside("range_decisions")(x,s,TRUE)
  x$good <- ifelse(x$role=="target",x$rate,1-x$rate)
  x$v <- x$valid_rate
  x
}
gates <- function(b,rows,cap) {
  lim <- limits(b,rows)
  lim$point["control"] <- b$verify-floor(b$verify*cap)
  # Screening discards a control only if its lower bound is above the cap.
  k <- qbinom(.975,b$screen,cap)
  bounds <- inside("range_bounds")(k+c(0,1),rep(b$screen,2),.025)
  stopifnot(bounds$lo[1]<=cap,bounds$lo[2]>cap)
  lim$screen[2] <- b$screen-k
  for (i in 1:K)
    lim$bound[i,2] <- b$verify - max_count(b$verify,.05/(4*rows*i),cap)
  lim
}

summarize_policy <- function(j,x,idx) {
  p <- policies[j,]
  b <- budgets[idx,]
  rows <- m[[p$goal]]
  cut <- gates(b,rows,p$cap)
  prob <- exact_choice(x,b,cut,TRUE)
  choose <- prob[-1]
  selected <- sum(choose)
  ref <- do.call(rbind,lapply(split(x,x$id),function(z) {
    target <- z$role=="target"
    data.frame(min_power=min(z$rate[target]), max_error=max(z$rate[!target]),
      power_lo=min(z$lo[target]),error_hi=max(z$hi[!target]),valid_lo=min(z$valid_lo),
      reference=if (all(z$status=="pass")) "pass" else if (any(z$status=="fail")) "fail" else "unresolved")
  }))
  trials <- alloc$n_item*alloc$n_subj
  first <- which.max(choose)
  cost <- rows*(K*b$screen + b$verify*sum(exact_pass(x,b$screen,cut$screen)))
  metrics <- data.frame(p,b,none=prob[1],selected,
    same_selected=sum(choose^2)/selected^2,mean_trials=sum(choose*trials)/selected,
    modal_participants=alloc$n_subj[first],modal_items=alloc$n_item[first],
    modal_conditional=choose[first]/selected,expected_fits=cost,
    over_five_if_selected=sum(choose[ref$max_error>.05])/selected,
    unresolved_if_selected=sum(choose[ref$reference=="unresolved"])/selected,
    false_choice=sum(choose[ref$max_error>p$cap | ref$min_power<.80 | tapply(x$v,x$id,min)<.99]))
  pairs <- data.frame(p[rep(1,K),],b[rep(1,K),],alloc,ref,probability=choose,row.names=NULL)
  list(metrics=metrics,pairs=pairs)
}
if (sys.nframe()==0L) {
  out <- list()
  for (i in seq_len(nrow(policies))) {
    x <- score_policy(i)
    for (idx in c(2,3)) out[[length(out)+1L]] <- summarize_policy(i,x,idx)
  }
  for (key in c("metrics","pairs"))
    write.csv(do.call(rbind,lapply(out,"[[",key)),paste0("validation/default_",key,".csv"),row.names=FALSE)
  message(length(out)," policy-budget combinations, using ",sum(vapply(draws,nrow,0L))," fitted studies.")
}
