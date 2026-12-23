# Rscript --vanilla validation/sequential_rules.R [generate|summarize] [profile ...]
# Run at the repository root. Retain estimates to compare rules on the same paths.
pkgload::load_all(".", compile = FALSE, quiet = TRUE)
args <- commandArgs(TRUE)
profiles <- c("reference", "loss", "slopes", "growing")
selected <- if (length(args) > 1) args[-1] else profiles
stopifnot(all(selected %in% profiles))
root <- "validation/sequential_rules"
dir.create(root, showWarnings = FALSE)
ref <- parameter_reference("3afc")
B <- 2048L
rules <- c("fixed", "power", "ci_width", "joint", "futility")
width <- 16
cutoff <- .5

generate <- function(profile) {
  loss <- if (profile == "loss") .10 else 0
  grow <- profile == "growing"
  design <- design_crossed(list(method = c("restudy", "retrieval")),
    participant_dropout = loss, attrition = loss, order_seed = 2026,
    position_balance = TRUE, max_run = if (!grow) 2, block_size = 8)
  # The saved paths used an absolute slope SD of 0.25 logits for both groups.
  slope_sd <- if (profile == "slopes") .25 else 0
  g <- calibrate_dgp(design, c(.60,.70), chance = ref$chance,
    subj_sd = c(ref$subj_sd, slope_sd), item_sd = c(ref$item_sd, slope_sd),
    corr_structure = 0,
    trial_process = trial_process(linear = -.4, lapse = c(.01,.08)))
  make_spec <- function(rule, w) specify_target(g, "method", "pp",
    criterion = rule, ci_width = w, prob_se_method = "joint_delta")
  looks <- if (grow) rep(48,3) else c(16,32,48)
  items <- if (grow) c(8,16,24) else 24
  seed <- 1202600L + match(profile, profiles)
  # A deliberately unattainable width records all looks. Verify every path.
  p <- evaluate_sequential_design(make_spec("ci_width", 1e-6), looks, items, B, seed)
  a <- p$analyses
  stopifnot(nrow(a) == 6L*B, !any(a$precise),
    !any(!p$boundaries$can_stop) || grow, !grow || !any(p$boundaries$can_stop[1:2]),
    all(vapply(split(p$schedule$trials, p$schedule$trials$first_look),
      function(tr) all(table(tr$cell_id, tr$trial_position)[1,] ==
                       table(tr$cell_id, tr$trial_position)[2,]), TRUE)))
  print(p$true_target_by_look)
  # Compare independent scoring below with actual decisions on the same
  # first eight studies per arm, including a single fixed analysis.
  for (rule in rules) {
    fixed <- rule == "fixed"
    kind <- if (fixed || rule == "futility") "power" else rule
    z <- evaluate_sequential_design(make_spec(kind, if (kind != "power") width),
      if (fixed) 48 else looks, if (fixed) 24 else items, 8L, seed,
      futility_z = if (rule == "futility") cutoff)
    if (fixed && grow) next # a fresh fixed schedule changes the item order
    for (arm in c("null","planned")) {
      h <- subset(z$analyses, condition == arm & decision != "continue")
      b <- terminals(subset(a, condition == arm & replication <= 8), p$boundaries, rule)
      stopifnot(identical(h$decision,b$outcome), all(h$n_used == b$n_used),
                isTRUE(all.equal(h$estimate,b$estimate,tolerance = 1e-8)),
                isTRUE(all.equal(h$lower,b$lo,tolerance = 1e-8)))
    }
  }
  saveRDS(list(seed=seed, schedule_id=p$schedule$schedule_id, targets=p$true_target_by_look,
               bounds=p$boundaries, paths=a[c("condition","replication","look","estimate",
                   "std_error","n_used","valid","status")]),
          file.path(root,paste0(profile,".rds")))
  message("Saved ", profile)
  TRUE
}

terminals <- function(a, b, rule) {
  fixed <- rule == "fixed"
  half <- qnorm(1 - (if (fixed) .05 else b$alpha[a$look])/2) * a$std_error
  eligible <- a$valid & b$can_stop[a$look] & (!fixed | a$look == 3)
  detects <- abs(a$estimate) > half
  precise <- 2*half <= width
  hit <- eligible & switch(rule, ci_width=precise, joint=precise & detects, detects)
  futile <- eligible & !hit & rule == "futility" & a$look < 3 &
    abs(a$estimate) < cutoff*a$std_error
  i <- which(hit | futile | a$look == 3)
  i <- i[!duplicated(a$replication[i])]
  transform(a, lo=estimate-half, hi=estimate+half, detected=valid & detects,
    outcome=ifelse(hit,"success",ifelse(futile,"futility",ifelse(valid,"complete","failed"))))[i,]
}

summarize <- function(profile) {
  x <- readRDS(file.path(root,paste0(profile,".rds")))
  b <- x$bounds
  do.call(rbind,lapply(c("null","planned"),function(arm) {
    paths <- subset(x$paths, condition == arm)
    truth <- x$targets$maximum_target[x$targets$condition==arm][1]
    fixed <- terminals(paths,b,"fixed")
    do.call(rbind,lapply(rules,function(rule) {
      t <- terminals(paths,b,rule)
      stopifnot(nrow(t)==B, identical(t$replication,seq_len(B)))
      ok <- t$valid
      cover <- ok & t$lo <= truth & t$hi >= truth
      ordinary <- ok & abs(t$estimate-truth) <= qnorm(.975)*t$std_error
      success <- t$outcome=="success"
      delta <- as.numeric(t$detected) - as.numeric(fixed$detected)
      ci <- function(n, total=B) unname(binom.test(n,total)$conf.int)
      data.frame(profile, arm, rule, truth, nsim=B, valid=sum(ok),
        success=sum(success), success_rate=mean(success),
        success_lo=ci(sum(success))[1], success_hi=ci(sum(success))[2],
        detected=sum(t$detected), detected_rate=mean(t$detected),
        detected_lo=ci(sum(t$detected))[1], detected_hi=ci(sum(t$detected))[2],
        diff_detection=mean(delta), paired_mcse=sd(delta)/sqrt(B),
        stopped_1=sum(t$look==1), stopped_2=sum(t$look==2), futile=sum(t$outcome=="futility"),
        people=mean(b$n_subj[t$look]), items=mean(b$n_item[t$look]),
        scheduled=mean(b$scheduled[t$look]), observed=mean(t$n_used),
        bias=mean(t$estimate[ok])-truth, mean_width=mean((t$hi-t$lo)[ok]),
        covered=sum(cover), coverage=sum(cover)/sum(ok), usable_coverage=mean(cover),
        coverage_lo=ci(sum(cover),sum(ok))[1], coverage_hi=ci(sum(cover),sum(ok))[2],
        ordinary_coverage=sum(ordinary)/sum(ok))
    }))
  }))
}
if (!length(args) || args[1]=="generate") {
  done <- parallel::mclapply(selected, generate, mc.cores=if (.Platform$OS.type=="windows") 1 else length(selected),
                             mc.set.seed=FALSE)
  stopifnot(all(vapply(done,isTRUE,TRUE)))
}
if (!length(args) || args[1]=="summarize") {
  result <- do.call(rbind,lapply(profiles,summarize))
  print(result[c("profile","arm","rule","success_rate","detected_rate","coverage","people")])
  write.csv(result,file.path(root,"summary.csv"),row.names=FALSE)
}
