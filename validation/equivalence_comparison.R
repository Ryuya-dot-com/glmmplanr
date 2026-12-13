# Paired checks, restricted to prespecified cases and indices of the holdout.
source("validation/equivalence_results.R")
library(glmmTMB)

# The fitted outcome is error. Average over both populations, reversing the sign.
contrast <- function(p) {
  sd <- sqrt(sum(exp(2*p[3:4])))
  integrate(function(z) {
    (plogis(-p[1]-.5*p[2]+sd*z)-plogis(-p[1]+.5*p[2]+sd*z))*dnorm(z)
  },-Inf,Inf,rel.tol=1e-9)$value * 100*(1-ref3$chance)
}

ml_fit <- function(y,t) {
  d <- data.frame(error=1-y,method=as.numeric(t$cell_id)-1.5,person=t$subj_id,word=t$item_id)
  fit <- glmmTMB(error~method+(1|person)+(1|word),family=binomial(),data=d,ziformula=~1,
    start=list(betazi=qlogis(ref3$chance)),map=list(betazi=factor(NA)),
    control=glmmTMBControl(parallel=1L))
  if (fit$fit$convergence!=0 || !isTRUE(fit$sdr$pdHess)) stop("ML convergence or Hessian")
  p <- fit$fit$par
  stopifnot(identical(names(p),c("beta","beta","theta","theta")),
            abs(plogis(fixef(fit)$zi[1])-ref3$chance)<1e-12)
  grad <- apply(diag(4)*1e-5,1,function(h) (contrast(p+h)-contrast(p-h))/2e-5)
  c(contrast(p),sqrt(drop(crossprod(grad,fit$sdr$cov.fixed%*%grad))))
}

# Intercept only the returned bootstrap vector in local copies for failure counts.
# No package namespace changes. Fit each B from the same post-response state.
bootstrap <- function(y,cfg,B) {
  refits <- NULL
  fit_via_cpp_cached <- glmmplanr:::fit_via_cpp_cached
  summarize_probability_fit <- glmmplanr:::summarize_probability_fit
  cpp_prob_bootstrap_batch_ws <- function(...) {
    refits <<- glmmplanr:::cpp_prob_bootstrap_batch_ws(...)
    refits
  }
  cpp_prob_bootstrap_batch <- function(...) {
    refits <<- glmmplanr:::cpp_prob_bootstrap_batch(...)
    refits
  }
  environment(summarize_probability_fit) <- environment(fit_via_cpp_cached) <- environment()
  cfg$sp$prob_se_method <- "bootstrap"
  cfg$sp$prob_boot <- as.integer(B)
  fit <- fit_via_cpp_cached(y,cfg$cache,cfg$sp,TRUE,"intercept_only",FALSE)
  stopifnot(length(refits)==B)
  list(values=100*c(fit$prob_est,fit$prob_se),draws=refits)
}
environment(bootstrap) <- asNamespace("glmmplanr")

paired <- function(b,ids,method) {
  a <- b$arm
  cfg <- settings(a)
  t <- cfg$schedule$trials
  seeds <- streams(a)
  stopifnot(all(cfg$cache$X_full[,2]==t$cell_id-1.5))
  do.call(rbind,lapply(ids,function(i) {
    s <- seeds[[i]]
    y <- glmmplanr:::with_rng_stream(s,glmmplanr:::simulate_fast_y_keep(cfg$cache))
    independent <- glmmplanr:::with_rng_stream(s,{
      u <- rnorm(2*a$people)[seq_len(a$people)]*ref3$subj_sd
      v <- rnorm(2*a$words)[seq_len(a$words)]*ref3$item_sd
      eta <- cfg$sp$dgp$mu_cells[t$cell_id]+u[t$subj_id]+v[t$item_id]
      rbinom(nrow(t),1,ref3$chance+(1-ref3$chance)*plogis(eta))
    })
    stopifnot(all(y$y==independent),!nzchar(b$status[i]))
    out <- function(label,values,failed=NA_integer_,note="") {
      data.frame(delta=a$delta,id=i,method=label,est=values[1],se=values[2],
        native=b$est[i],native_se=b$se[i],failed=failed,note=note,row.names=NULL)
    }
    if (method=="ml") {
      note <- character()
      val <- tryCatch(withCallingHandlers(ml_fit(independent,t),warning=function(w) {
        note <<- c(note,conditionMessage(w))
        invokeRestart("muffleWarning")
      }),error=function(e) {
        note <<- c(note,conditionMessage(e))
        c(NA_real_,NA_real_)
      })
      return(out("ML",val,note=paste(note,collapse=" / ")))
    }
    fits <- lapply(c(99L,399L),function(B) glmmplanr:::with_rng_stream(s,{
      sim <- glmmplanr:::simulate_fast_y_keep(cfg$cache)
      bootstrap(sim,cfg,B)
    }))
    stopifnot(identical(fits[[1]]$draws,fits[[2]]$draws[1:99]))
    do.call(rbind,lapply(fits,function(f) {
      stopifnot(abs(f$values[1]-b$est[i])<1e-8)
      out(paste0("B",length(f$draws)),f$values,sum(!is.finite(f$draws)))
    }))
  }))
}

run_pairs <- function(path,method) {
  idx <- match(screen_grid,truths)
  name <- file.path(path,"equivalence_confirm.rds")
  blocks <- if (file.exists(name)) readRDS(name)$blocks[idx] else
    lapply(file.path(path,"equivalence_confirm_blocks",sprintf("%03d.rds",idx)),readRDS)
  stopifnot(all(vapply(blocks,function(b) b$arm$delta,0)==screen_grid))
  size <- if (method=="ml") 32L else 2L
  work <- expand.grid(arm=seq_along(blocks),chunk=0:15)
  pieces <- parallel::mclapply(seq_len(nrow(work)),function(j) {
    part <- paired(blocks[[work$arm[j]]],work$chunk[j]*size+seq_len(size),method)
    cat(format(Sys.time(),"%T"),method,j,"/",nrow(work),"finite",sum(is.finite(part$se)),"\n")
    part
  },mc.cores=if (.Platform$OS.type=="windows") 1L else as.integer(Sys.getenv("EQUIV_CORES","8")),
      mc.set.seed=FALSE)
  stopifnot(all(vapply(pieces,is.data.frame,TRUE)))
  results <- do.call(rbind,pieces)
  stopifnot(nrow(results)==if (method=="ml") 2560L else 320L)
  saveRDS(results,file.path(path,paste0("equivalence_",method,".rds")))
}
if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(args[1] %in% c("ml","boot"))
  run_pairs(args[2],args[1])
}
