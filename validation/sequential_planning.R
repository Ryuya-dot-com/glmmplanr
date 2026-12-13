# Run from the repository root with Rscript --vanilla validation/sequential_planning.R
# Wilson MC intervals describe pointwise uncertainty. Reuse the same 3AFC studies
# to reconstruct the warning-only decisions from the full deferred histories.
# A false-positive rate near .05 has MCSE .0048 at 2048 independent paths.
pkgload::load_all(".", compile=FALSE, quiet=TRUE)
for (task in c("3afc", "3afc_balanced", "binary")) {
  forced <- task != "binary"
  d <- design_crossed(list(condition=c("a","b")),
                      order_seed=if (task != "3afc_balanced") 123)
  g <- calibrate_dgp(d, if (forced) c(.60,.70) else c(.45,.55),
    subj_sd=.6,item_sd=.5,chance=if (forced) 1/3 else 0,
    trial_process=if (forced) trial_process(linear=-.4,lapse=c(.01,.08)))
  sp <- specify_target(g,"condition",scale="pp",prob_se_method="joint_delta")
  r <- evaluate_sequential_design(sp,looks=c(16,32,48),n_item=24,
                                  nsim=2048,seed=if (forced) 8172202 else 8172201)
  stopifnot(identical(r$boundaries$can_stop, if (task=="3afc") c(FALSE,FALSE,TRUE) else rep(TRUE,3)))
  print(r$true_target_by_look)
  # Reconstruct first crossings, coverage, denominators and work from the raw paths.
  for (arm in c("planned","null")) {
    a <- subset(r$analyses,condition==arm)
    b <- subset(r$performance,condition==arm)
    last <- !duplicated(a$replication,fromLast=TRUE)
    passed <- a$valid & abs(a$estimate) > r$boundaries$critical_z[a$look] * a$std_error
    if (task == "3afc") {
      # The same observations and deterministic joint-delta SEs under the prior rule.
      # Reconstruct the first crossing without re-fitting the data.
      idx <- which(passed | a$look==3L)
      end <- idx[!duplicated(a$replication[idx])]
      old <- subset(read.csv("validation/sequential_3afc_warn.csv"),condition==arm)
      stopifnot(sum(passed[end])==old$n_detected,
                abs(mean(a$estimate[end])-b$true_target-old$bias)<1e-7,
                mean(a$n_used[end])==old$expected_trials,
                abs(mean(a$lower[end]<=b$true_target & a$upper[end]>=b$true_target)-old$coverage)<1e-10)
    }
    passed <- passed & r$boundaries$can_stop[a$look]
    stopifnot(sum(last)==2048,all(!passed[!last]),all(passed[last] | a$look[last]==3L),
      sum(passed)==b$n_detected,mean(a$n_used[last])==b$expected_trials,
      mean(a$lower[last & a$valid]<=b$true_target & a$upper[last & a$valid]>=b$true_target)==b$coverage)
  }
  print(r$performance)
  write.csv(r$performance,paste0("validation/sequential_",task,".csv"),row.names=FALSE)
  write.csv(r$by_look,paste0("validation/sequential_",task,"_looks.csv"),row.names=FALSE)
}

# Stress test for a growing bank. Same draws for every matched rule comparison.
growing <- lapply(c(0, -.4, -1.5, -3), function(trend) {
  d <- design_crossed(list(task=c("A","B")), "crossed")
  g <- calibrate_dgp(d, c(.60,.70), subj_sd=.4, item_sd=.3,
                     trial_process=trial_process(linear=trend))
  sp <- specify_target(g,"task","pp",prob_se_method="joint_delta")
  r <- evaluate_sequential_design(sp, c(96,96), c(4,24), nsim=64,
                                  seed=90212, spending="equal")
  a <- subset(r$analyses, condition=="null")
  # Two-sided detection by the last look is equivalent to any crossing.
  any_hit <- tapply(a$valid & abs(a$estimate)>r$boundaries$critical_z[a$look]*a$std_error,
                    a$replication,any)
  null <- subset(r$performance,condition=="null")
  t <- subset(r$true_target_by_look,condition=="null")
  stopifnot(length(any_hit)==64, null$n_valid==64, abs(t$true_target[2])<1e-8,
            t$can_stop[1]==(trend==0),
            !any(a$decision[!a$can_stop]!="continue"))
  data.frame(trend,first_pp=t$true_target[1],final_pp=t$true_target[2],nsim=64,
             detections_unrestricted=sum(any_hit),detections_default=null$n_detected,
             default_lo=null$detection_lo,default_hi=null$detection_hi)
})
write.csv(do.call(rbind,growing),"validation/sequential_growing.csv",row.names=FALSE)
