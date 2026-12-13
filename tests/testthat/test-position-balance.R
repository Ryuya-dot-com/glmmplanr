test_that("shared orders balance position in every complete cohort without changing allocation", {
  d <- design_crossed(list(group = c("X","Y"), method = c("a","b","c")),
                      between_subj = "group", position_balance = TRUE,
                      order_seed = 130, max_run = 2)
  set.seed(901)
  saved <- .Random.seed
  s <- generate_design_schedule(d, 18, 24)
  expect_identical(.Random.seed, saved)
  expect_identical(s, generate_design_schedule(d, 18, 24))
  a <- s$trials
  for (part in split(a, (a$subj_id - 1L) %/% d$k_subj))
    expect_true(all(table(part$cell_id, part$trial_position) == 1L))
  expect_false(identical(a$item_id[a$subj_id==1], a$item_id[a$subj_id==7]))
  expect_true(all(vapply(split(a$cell_id,a$subj_id),function(x) max(rle(x)$lengths)<=2, TRUE)))
  d$position_balance <- FALSE
  t <- generate_design_schedule(d, 18, 24)
  ids <- function(x) sort(paste(x$subj_id,x$item_id,x$cell_id))
  expect_identical(ids(a), ids(t$trials))
  expect_false(identical(s$schedule_id,t$schedule_id))
  # The previous saved design format omits the new flag.
  d$position_balance <- NULL
  expect_identical(t, generate_design_schedule(d,18,24))
  d <- design_testlet(list(task=c("A","B")), testlet_size=3L,
                      position_balance=TRUE,order_seed=12,max_run=3)
  t <- generate_design_schedule(d,8,12)$trials
  expect_true(all(table(t$cell_id,t$trial_position)==4L))
  expect_true(all((t$item_id-1L)%%3L == (t$trial_position-1L)%%3L))
  expect_true(all(rle(t$testlet_id)$lengths%%3L == 0L))
})

test_that("unsupported allocation and order combinations fail explicitly", {
  f <- list(task=c("a","b"))
  expect_error(design_crossed(f,position_balance=NA),"position_balance")
  expect_error(design_crossed(f,position_balance=TRUE),"order_seed")
  for (type in c("crossed","between_item"))
    expect_error(design_crossed(f,type,position_balance=TRUE,order_seed=1),"position_balance")
  expect_error(design_crossed(f,items_per_subject=8,position_balance=TRUE,order_seed=1),"position_balance")
})

test_that("sequential decisions distinguish position balance from changes in the item bank", {
  d <- design_crossed(list(method=c("a","b")),order_seed=87,position_balance=TRUE)
  g <- calibrate_dgp(d,c(.6,.7),chance=1/3,subj_sd=.65,item_sd=.45,
                     trial_process=trial_process(linear=-.4,lapse=c(.01,.08)))
  h <- g
  h$design$position_balance <- FALSE
  expect_false(glmmplanr:::dgp_is_equivalent(g,h))
  sp <- specify_target(g,"method","pp",prob_se_method="joint_delta")
  p <- evaluate_sequential_design(sp,c(8,12),12,nsim=2)
  expect_true(all(p$boundaries$can_stop))
  expect_true(all(abs(p$true_target_by_look$difference)<1e-8))
  expect_match(report_plan(p, print_output = FALSE), "balance conditions by position")
  expect_warning(q <- evaluate_sequential_design(sp,c(8,12),c(4,12),nsim=2),
                 class="glmmplanr_target_drift")
  expect_identical(q$boundaries$can_stop,c(FALSE,TRUE))
  for (k in 1:2) {
    t <- subset(q$schedule$trials, first_look<=k)
    z <- table(t$cell_id,t$trial_position)
    expect_equal(unname(z[1,]),unname(z[2,]))
  }
})

test_that("participant exports and external answer keys preserve recorded trial identities", {
  d <- design_crossed(list(method=c("a","b")),order_seed=22,position_balance=TRUE)
  g <- calibrate_dgp(d,c(.45,.6),subj_sd=.5,item_sd=.4)
  p <- evaluate_sequential_design(specify_target(g,"method"),c(12,16),6,nsim=2)
  s <- p$schedule
  dir <- tempfile()
  m <- export_schedule(s,format="pcibex",path=dir,look=1,response_keys=1:3)
  expect_equal(m$pcibex_counter,c(0,4:11,1:3))
  expect_true(all(m$position_balance & m$response_keys=="1 2 3"))
  expect_true(any(grepl('"123"',readLines(file.path(dir,"template.js")))))
  last <- export_schedule(s,format="pcibex",path=tempfile(),look=2)
  expect_equal(last$pcibex_counter,0:3)
  expect_error(export_schedule(s,look=1,path=tempfile(),response_keys=c("x","2")),"digit")
  log <- read.csv(file.path(dir,"trials.csv"))
  k <- expand.grid(item_id=1:6, cell_id=1:2)
  k$correct_response <- 1L + (k$item_id+k$cell_id)%%3L
  log$response <- 1L + (log$item_id+log$cell_id)%%3L
  log$response[1:2] <- c(NA,1+log$response[2]%%3)
  scored <- score_schedule(s,log[nrow(log):1,],k,1,1:3)
  expect_identical(scored$y,c(NA_integer_,0L,rep(1L,nrow(scored)-2L)))
  expect_equal(analyze_sequential_look(p,1,scored)$n_used,71)
  expect_error(score_schedule(s,log,k),"cumulative")
  expect_error(score_schedule(s,log,k,2),"trial_id")
  expect_error(score_schedule(s,rbind(log,log[1,]),k,1),"trial_id")
  expect_error(score_schedule(s,transform(log, response=4),k,1,1:3),"unexpected")
  expect_error(score_schedule(s,transform(log, response=""),k,1),"Blank")
  expect_error(score_schedule(s,transform(log, schedule_id="other"),k,1),"schedule_id")
  expect_error(score_schedule(s,transform(log, item_id=1),k,1),"disagrees")
  expect_error(score_schedule(s,log,rbind(k,k),1),"exactly")
  expect_error(score_schedule(s,log,k[-1,],1),"exactly")
  expect_error(score_schedule(s,log,transform(k,correct_response=NA),1),"complete")
  expect_error(score_schedule(s,log,transform(k,correct_response=0),1,1:3),"unexpected")
})

test_that("word learning example balances answers and keeps keys off the test screen", {
  skip_if_not_installed("jsonlite")
  bank <- read.csv(system.file("examples","word_learning.csv",package="glmmplanr",mustWork=TRUE))
  d <- design_crossed(list(method=c("restudy","retrieval")),order_seed=2026,
                      position_balance=TRUE,max_run=2)
  s <- generate_design_schedule(d,2,24)
  f <- tempfile()
  m <- export_schedule(s,data.frame(item_id=bank$item_id,stimulus=bank$cue),
                       "jspsych",f,response_keys=1:3)
  node <- jsonlite::read_json(file.path(f,m$file[1]),simplifyVector=TRUE)
  tr <- node$timeline_variables[[1]]
  expect_false("correct_response" %in% names(tr))
  expect_true(all(table(tr$method, bank$correct_response[tr$item_id])==4L))
  loader <- readLines(file.path(f,"timeline.js"))
  expect_true(any(grepl('choices: ["1","2","3"]',loader,fixed=TRUE)))
  expect_true(any(grepl("data.timeline_variables",loader,fixed=TRUE)))
  x <- s$trials[c("schedule_id","trial_id")]
  x$response <- as.character(bank$correct_response[s$trials$item_id])
  expect_true(all(score_schedule(s,x,bank,response_keys=1:3)$y==1))
  expect_error(score_schedule(s,x,bank,look=1),"sequential")
})
