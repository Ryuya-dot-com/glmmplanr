# Vary empirical reference probabilities within each policy, retaining
# a common reference draw across the two simulation budgets.
source("validation/default_comparison.R")
source("validation/range_precision.R")
N <- 2048L
results <- read.csv("validation/default_metrics.csv")
for (j in seq_len(nrow(policies))) {
  x <- score_policy(j)
  stopifnot(all(x$v==1))
  set.seed(10670000L+j,kind="L'Ecuyer-CMRG")
  p <- cbind(x$good,matrix(rbinom(N*nrow(x),x$nsim,x$good)/x$nsim,nrow(x),N))
  for (idx in c(2,3)) {
    b <- budgets[idx,]
    lim <- gates(b,m[[policies$goal[j]]],policies$cap[j])
    w <- bootstrap_choice(x,p,b,lim)
    i <- which(results$policy==j & results$verify==b$verify)
    for (name in c("none","same_selected")) {
      v <- if(name=="none") w[1,] else w["same_selected",]
      stopifnot(all(is.finite(v)),abs(v[1]-results[[name]][i])<1e-9)
      q <- quantile(v[-1],c(.025,.975))
      results[i,paste0(name,c("_low","_high"))] <- as.list(q)
    }
  }
}
write.csv(results,"validation/default_sensitivity.csv",row.names=FALSE)
