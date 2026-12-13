# Recount supplementary data and calculate paired differences in decisions.
source("validation/equivalence_sensitivity.R")
decisions <- function(d) !nzchar(d$status) & inside(d$est,d$se,.04)
score_set <- function(d) {
  stopifnot(length(unique(d$delta))==1L)
  score_draws(d$est,d$se,!nzchar(d$status),d$delta[1],.04)
}
paired_diff <- function(d,other) {
  stopifnot(nrow(d)==nrow(other),all(d$id==other$id),all(d$delta==other$delta))
  diff <- as.integer(decisions(d))-as.integer(decisions(other))
  end_move <- abs(d$est-other$est)+qnorm(.96)*abs(d$se-other$se)
  good <- !nzchar(d$status) & !nzchar(other$status)
  data.frame(changed=sum(diff!=0),gained=sum(diff>0),lost=sum(diff<0),
    change=mean(diff),paired_mcse=sd(diff)/sqrt(length(diff)),
    mean_max_end_shift=mean(end_move[good]),max_end_shift=max(end_move[good]))
}
each <- function(d,groups,fn) {
  out <- do.call(rbind,lapply(split(d,d[groups],drop=TRUE),fn))
  rownames(out) <- NULL
  out
}

diagnostics <- function(path,out=path) {
  save_table <- function(d,name) write.csv(d,file.path(out,paste0("equivalence_",name,".csv")),row.names=FALSE)
  read_run <- function(name) readRDS(file.path(path,paste0("equivalence_",name,".rds")))
  x <- read_run("confirm")
  alpha <- x$settings$choice$alpha
  stopifnot(alpha==.04)
  hold <- do.call(rbind,lapply(x$blocks,function(b)
    data.frame(delta=b$arm$delta,est=b$est,se=b$se,status=b$status)))
  alt <- each(hold,"delta",function(d) {
    z <- score_draws(d$est,d$se,!nzchar(d$status),d$delta[1],.05,tail=.05/40)
    change <- as.integer(!nzchar(d$status) & inside(d$est,d$se,.05))-as.integer(decisions(d))
    stopifnot(all(change>=0))
    v <- !nzchar(d$status)
    data.frame(z,change=mean(change),paired_mcse=sd(change)/sqrt(nrow(d)),
      coverage92=mean(abs(d$est[v]-d$delta[v])<=qnorm(.96)*d$se[v]),
      below92=mean(d$est[v]+qnorm(.96)*d$se[v]<d$delta[v]),
      above92=mean(d$est[v]-qnorm(.96)*d$se[v]>d$delta[v]),
      below95=mean(d$est[v]+qnorm(.975)*d$se[v]<d$delta[v]),
      above95=mean(d$est[v]-qnorm(.975)*d$se[v]>d$delta[v]))
  })
  save_table(alt,"alpha")
  a <- variants(x$settings$choice)
  blocks <- read_run("sensitivity")
  stopifnot(length(blocks)==nrow(a))
  d <- do.call(rbind,lapply(seq_along(blocks),function(i) {
    b <- blocks[[i]]
    z <- b$draws
    stopifnot(identical(b$arm,a[i,]),abs(b$calibration$truth-a$delta[i])<.001,
      all(table(z$mode)==128),!anyDuplicated(z[c("mode","id")]))
    z$id <- z$id+(a$block[i]-1L)*128L
    data.frame(variant=a$variant[i],delta=a$delta[i],z)
  }))
  scores <- each(d,c("variant","mode","delta"),function(z) {
    stopifnot(nrow(z)==512L)
    data.frame(variant=z$variant[1],mode=z$mode[1],mean_nobs=mean(z$nobs),score_set(z))
  })
  stopifnot(nrow(scores)==75L)
  save_table(scores,"sensitivity")
  slopes <- each(subset(d,variant %in% c("person","word","both")),c("variant","delta"),function(z) {
    data.frame(variant=z$variant[1],delta=z$delta[1],
      paired_diff(subset(z,mode=="intercept_only"),subset(z,mode=="uncorrelated")))
  })
  save_table(slopes,"slopes")
  pairs <- rbind(read_run("ml"),read_run("boot"))
  pairs$status <- ifelse(is.finite(pairs$est) & is.finite(pairs$se) & pairs$se>0,"","invalid")
  comp <- each(pairs,c("method","delta"),function(z) {
    b <- x$blocks[[match(z$delta[1],truths)]]
    m <- z$method[1]
    stopifnot(identical(sort(z$id),seq_len(if(m=="ML") 512L else 32L)),
      all(b$est[z$id]==z$native),all(b$se[z$id]==z$native_se),!any(nzchar(b$status[z$id])))
    main <- transform(z,est=native,se=native_se,status="")
    data.frame(method=m,score_set(z),reference_rate=mean(decisions(main)),
      notes=sum(nzchar(z$note)),failed_refits=if(m=="ML") NA_integer_ else sum(z$failed),
      paired_diff(z,main))
  })
  save_table(comp,"methods")
  stability <- each(subset(pairs,method!="ML"),"delta",function(z)
    data.frame(delta=z$delta[1],paired_diff(subset(z,method=="B399"),subset(z,method=="B99"))))
  save_table(stability,"bootstrap")
  cat("Unique generated studies in sensitivity analysis:",sum(a$n),"\n")
  cat("Largest absolute calibration discrepancy in percentage points:",
      max(abs(vapply(blocks,function(b) b$calibration$truth-b$arm$delta,0.))),"\n")
  print(comp[c("method","delta","n_valid","equivalent","notes","failed_refits","changed")])
  print(stability)
}
if (sys.nframe()==0L) do.call(diagnostics,as.list(commandArgs(TRUE)))
