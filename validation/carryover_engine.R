# Paired likelihood check for the one-direction analysis, using the first
# 1,024 independent confirmation draws per arm at 48 x 24. Run with 'fit'
# to create the archive, or 'score' to recount it without glmmTMB.
source("validation/carryover_results.R")
args <- commandArgs(TRUE)
stopifnot(args[1] %in% c("fit","score"))
path <- if (length(args) > 1L) args[2] else "validation"
out <- if (length(args) > 2L) args[3] else path
native <- readRDS(file.path(path,"carryover_confirm.rds"))
ids <- c(5L,8L)
ref_arms <- Filter(function(r) r$arm$id %in% ids, native$runs)
stopifnot(native$phase == "confirm",length(ref_arms) == 4L,
  identical(vapply(ref_arms, function(r) r$arm$id, 0L), rep(ids,2)),
  identical(vapply(ref_arms, function(r) r$arm$planned, FALSE), c(FALSE,FALSE,TRUE,TRUE)))
N <- 1024L

fit_ml <- function(z, check) {
  # P(error) = (1 - chance) * logistic(-eta). Fix zero inflation, then reverse
  # the sign of the method coefficient to return to the success scale.
  dat <- data.frame(error = 1L-z$y, method = z$x[,2], BA = z$x[,3],
                    person = factor(z$sid), word = factor(z$iid))
  messages <- character()
  fit <- tryCatch(withCallingHandlers(
    glmmTMB::glmmTMB(error ~ method + BA + (1 | person) + (1 | word),
      family = binomial(), data = dat, ziformula = ~1,
      start = list(betazi = qlogis(1/3)), map = list(betazi = factor(NA)),
      control = glmmTMB::glmmTMBControl(parallel = 1L)),
    warning = function(w) {
      messages <<- c(messages,conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
  if (inherits(fit,"error")) return(list(est=NA_real_,se=NA_real_,status="error",note=conditionMessage(fit)))
  if (check) {
    eta <- predict(fit,type="link")
    stopifnot(max(abs(predict(fit,type="zprob")-1/3)) < 1e-10,
              max(abs(predict(fit,type="response")-2/3*plogis(eta))) < 1e-10)
  }
  status <- if (fit$fit$convergence != 0L) "optimizer" else if (!isTRUE(fit$sdr$pdHess)) "hessian" else "ok"
  est <- se <- NA_real_
  if (status == "ok") {
    est <- -unname(glmmTMB::fixef(fit)$cond["method"])
    se <- sqrt(as.matrix(vcov(fit)$cond)["method","method"])
    if (!is.finite(est) || !is.finite(se) || se <= 0) status <- "invalid"
  }
  list(est=est, se=se, status=status, note=paste(messages, collapse=" | "))
}

run_ml <- function(r) {
  cfg <- setup(r$arm$id)
  cat("Replaying",r$arm$id,if (r$arm$planned) "planned" else "null","\n")
  tab <- lapply(seq_len(N),function(i) {
    z <- sample_study(cfg,r$arm$first_seed+i-1L,r$beta,i == 1L)
    stopifnot(r$counts[i,"y_check"] == sum(z$y*seq_along(z$y)))
    f <- fit_ml(z,i == 1L)
    data.frame(est=f$est,se=f$se,status=f$status,note=f$note)
  })
  do.call(rbind,tab)
}
if (args[1] == "fit") {
  versions <- sapply(c("glmmTMB","TMB","glmmplanr"),function(p) as.character(packageVersion(p)))
  ml <- parallel::mclapply(ref_arms,run_ml,mc.cores=if (.Platform$OS.type == "windows") 1L else 4L,
                           mc.set.seed=FALSE)
  stopifnot(all(vapply(ml,is.data.frame,TRUE)))
  saveRDS(list(versions=versions,arms=lapply(ref_arms,"[[","arm"),ml=ml),
          file.path(out,"carryover_engine.rds"))
} else {
  saved <- readRDS(file.path(path,"carryover_engine.rds"))
  stopifnot(identical(saved$arms,lapply(ref_arms,"[[","arm")))
  ml <- saved$ml
  versions <- saved$versions
}
print(versions)
print(table(unlist(lapply(ml,"[[","status"))))
print(table(unlist(lapply(ml,"[[","note"))))
B <- function(i,engine) {
  if (engine == "regularized") return(ref_arms[[i]]$estimates[,2,seq_len(N)])
  tab <- ml[[i]]
  stopifnot(nrow(tab) == N)
  b <- rbind(tab$est,tab$se)
  b[,tab$status != "ok"] <- NA_real_
  b
}
res <- do.call(rbind,lapply(1:2,function(k) {
  do.call(rbind,lapply(c("regularized","glmmTMB"),function(engine)
    data.frame(id=ids[k],engine,score(B(k,engine),B(k+2,engine),ref_arms[[k+2]]$beta))))
}))
print(res)
write.csv(res,file.path(out,"carryover_engine.csv"),row.names=FALSE)
