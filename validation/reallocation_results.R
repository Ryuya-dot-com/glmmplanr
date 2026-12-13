# Summaries from retained estimates. Never pool the three stages.
source("validation/reallocation_study.R")

recount_stage <- function(stage,path) {
  x <- readRDS(file.path(path,paste0("reallocation_",stage,".rds")))
  choice <- if(stage=="confirm") read.csv(file.path(path,"reallocation_choice.csv"))$plan
  a <- designs(stage,choice)
  stopifnot(identical(x$settings$arms,a),identical(x$settings$reference,ref3),
            length(x$blocks)==nrow(a),!anyDuplicated(c(a$seed,a$order_seed)))
  for(i in seq_along(x$blocks)) {
    b <- x$blocks[[i]]
    y <- b$draws
    stopifnot(identical(b$arm,a[i,]),abs(b$truth-a$delta[i])<.001,nrow(y)==a$n[i],
      !anyNA(y$valid),all(!y$valid | (is.finite(y$estimate) & is.finite(y$std_error) & y$std_error>0)))
  }
  groups <- unique(a[c("plan","people","words","total","delta")])
  tail <- switch(stage,search=.025,confirm=.05/40,compare=.05/24)
  ans <- do.call(rbind,lapply(seq_len(nrow(groups)),function(i) {
    g <- groups[i,]
    ix <- a$plan==g$plan & a$delta==g$delta
    y <- do.call(rbind,lapply(x$blocks[ix],"[[","draws"))
    scores <- score_draws(y$estimate,y$std_error,y$valid,g$delta,.04,tail=tail)
    if(stage=="compare") scores[c("rule","valid_rule")] <- NULL
    z <- (y$estimate[y$valid]-g$delta)/y$std_error[y$valid]
    data.frame(g[1:4],scores,coverage92=mean(abs(z)<=qnorm(.96)),
      below92=mean(z < -qnorm(.96)),above92=mean(z > qnorm(.96)),row.names=NULL)
  }))
  stopifnot(all(ans$n==switch(stage,search=2048L,confirm=32768L,compare=16384L)))
  ans
}

rank_plans <- function(tab) {
  r <- do.call(rbind,lapply(split(tab,tab$plan),function(g) {
    stopifnot(identical(sort(g$delta),screen_grid))
    power <- g$role=="power"
    data.frame(g[1,1:4],min_power=min(g$rate[power]),lower_power=min(g$rate_lo[power]),
      max_error=max(g$worst_rate[!power]),upper_error=max(g$worst_hi[!power]),
      lower_valid=min(g$valid_lo),eligible=all(g$rule=="pass" & g$valid_rule=="pass"))
  }))
  stopifnot(nrow(r)==nrow(plans),
    with(r,all(eligible==(lower_power>=.80 & upper_error<=.05 & lower_valid>=.99))))
  r[order(r$total,r$words),]
}

compare_plans <- function(z) {
  people <- subset(z,words==36L)
  words <- subset(z,people==192L)
  stopifnot(nrow(people)==6L,nrow(words)==6L,all(people$total==words$total),
    all(people$delta==words$delta),all(people$n==words$n))
  p <- people$rate
  w <- words$rate
  data.frame(total=people$total,delta=people$delta,people=people$people,words=words$words,
    rate_more_people=p,rate_more_words=w,difference=p-w,
    mcse=sqrt((p*(1-p)+w*(1-w))/people$n),
    lower=people$rate_lo-words$rate_hi,upper=people$rate_hi-words$rate_lo)
}

score_stage <- function(stage,path,out=path) {
  tab <- recount_stage(stage,path)
  write_table <- function(x,s) write.csv(x,file.path(out,paste0("reallocation_",s,".csv")),row.names=FALSE)
  write_table(tab,stage)
  if(stage=="search") {
    ranks <- rank_plans(tab)
    write_table(ranks,"allocations")
    print(ranks,digits=5)
    chosen <- head(subset(ranks,eligible),1L)
    write_table(chosen,"choice")
    if(!nrow(chosen)) message("No qualifying allocation")
  } else if(stage=="compare") {
    contrasts <- compare_plans(tab)
    write_table(contrasts,"differences")
    print(contrasts,digits=5)
  } else {
    stopifnot(nrow(tab)==11L,sum(tab$role=="error")==6L,sum(tab$role=="power")==3L)
    print(tab[c("delta","n_valid","rate","rate_lo","worst_hi","rule","valid_rule","coverage95")],digits=5)
  }
}
if(sys.nframe()==0L) do.call(score_stage,as.list(commandArgs(TRUE)))
