# Verify the error limits and the analytic survivor calculation with new counts.
source("validation/default_comparison.R")
metrics <- read.csv("validation/default_metrics.csv")
pairs <- read.csv("validation/default_pairs.csv")
stopifnot(nrow(metrics)==60, nrow(pairs)==300,
  max(abs(metrics$selected+metrics$none-1))<1e-10)
for (i in seq_len(nrow(grid))) {
  r <- grid[i,]
  upper <- function(k) binom.test(k,r$n,alternative="less",conf.level=1-r$tail)$conf.int[2]
  stopifnot(upper(r$allowed)<=r$cap,upper(r$allowed+1)>r$cap)
}
# Independent streams for both banks and direct replay of each new condition.
local({
  source("validation/default_reference.R",local=TRUE)
  for (i in seq_len(nrow(cells))) {
    j <- match(i,blocks)
    a <- cells[i,]
    z <- inside("evaluate_design_point")(specs[[a$j]],a$n_subj,a$n_item,nsim=2,
      stream_seeds=inside("derive_rep_substreams")(streams[[j]],2),keep_estimates=TRUE)
    stopifnot(identical(attr(z,"estimates"), extra$results[[j]]$draws[1:2,]))
  }
})
B <- 32768L
for (j in seq_len(nrow(policies))) {
  x <- score_policy(j)
  stopifnot(all(x$nsim[x$truth_pp==0]==32768),
            all(x$nsim[abs(x$truth_pp) %in% c(5,9)]==12288))
  for (idx in c(2,3)) {
    b <- budgets[idx,]
    p <- policies[j,]
    selected <- subset(pairs,policy==j & verify==b$verify)
    result <- subset(metrics,policy==j & verify==b$verify)
    stopifnot(nrow(selected)==K,nrow(result)==1L)
    cut <- gates(b,m[[p$goal]],p$cap)
    # Test thresholds against both adjacent counts on the original error scale.
    for (k in 0:K) {
      n <- if (k) b$verify else b$screen
      permitted <- n - if (k) cut$bound[k,2] else cut$screen[2]
      y <- data.frame(role=rep("false_positive",m[[p$goal]]*max(1,k)),
                      nsim=n,n_valid=n,n_difference=0,n_both=0,n_equivalent=0)
      y$n_difference[1:2] <- permitted+0:1
      s <- inputs$difference$settings
      s$max_error <- p$cap
      z <- inside("range_decisions")(y,s,k>0)$status[1:2]
      stopifnot(identical(if (k) z=="pass" else z!="fail",c(TRUE,FALSE)))
    }
    # Compare observed and predicted choice counts including abstention.
    set.seed(10660000L+2L*j+idx,kind="L'Ecuyer-CMRG")
    freq <- tabulate(search(x,b,cut)$checked+1L,K+1L)
    w <- c(result$none,selected$probability)
    for (l in seq_along(freq)) {
      ci <- binom.test(freq[l],B,conf.level=1-.01/(nrow(metrics)*(K+1)))$conf.int
      stopifnot(w[l]>=ci[1]-1e-11,w[l]<=ci[2]+1e-11)
    }
  }
}
message("Verified 45 GLMM cells, ",nrow(grid)," error limits and ",
        nrow(metrics)*B," independent two-stage choice simulations.")
