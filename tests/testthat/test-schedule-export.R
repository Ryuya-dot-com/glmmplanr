test_that("randomization preserves allocation, whole testlets, block and run limits", {
  d <- design_testlet(list(condition=c("a","b")), testlet_size=2,
                      order_seed=88, block_size=4, max_run=2)
  set.seed(330)
  seed <- .Random.seed
  s <- generate_design_schedule(d,8,16)
  expect_identical(.Random.seed,seed)
  expect_identical(generate_design_schedule(d,8,16),s)
  t <- s$trials
  expect_equal(t$trial_position,rep(1:16,8))
  expect_equal(t$block_id,rep(rep(1:4,each=4),8))
  expect_equal(t$trial_id,seq_len(128))
  expect_true(all(rle(t$testlet_id)$lengths %% 2L == 0L))
  expect_true(all(vapply(split(t$cell_id,t$subj_id),function(x) max(rle(x)$lengths)==2L,TRUE)))
  d$order_seed <- NULL
  d$max_run <- NULL
  original <- generate_design_schedule(d,8,16)$trials
  allocation <- function(z) sort(paste(z$subj_id,z$list_id,z$item_id,z$cell_id))
  expect_identical(allocation(t),allocation(original))
  expect_error(design_crossed(list(),max_run=1),"order_seed")
  expect_error(generate_design_schedule(design_crossed(list(),order_seed=7,max_run=2),4,6),"infeasible")
})

test_that("UTF-8 CSV, PCIbex groups and list exports retain order and unique stimuli", {
  d <- design_crossed(list(task=c("a","b")),order_seed=33,items_per_subject=6,item_seed=9)
  s <- generate_design_schedule(d,8,12)
  words <- expand.grid(item_id=1:12,cell_id=1:2)
  words$stimulus <- paste0("\u732b, \"word\" ",seq_len(nrow(words)))
  folder <- tempfile()
  manifest <- export_schedule(s,words,"psychopy",folder)
  read <- function(path) read.csv(path,fileEncoding="UTF-8",check.names=FALSE)
  expect_equal(manifest$order_seed,rep(33,8))
  expect_equal(manifest$item_seed,rep(9,8))
  expect_equal(length(unique(manifest$file)),8)
  rows <- do.call(rbind,lapply(file.path(folder,manifest$file),read))
  expect_equal(rows$trial_id,s$trials$trial_id)
  expect_equal(rows$stimulus,words$stimulus[rows$item_id+(rows$cell_id-1)*12])
  expect_error(export_schedule(s,words,"psychopy",folder),"exist")
  expect_error(export_schedule(s,words,"pcibex",tempfile(),"list"),"differ")
  expect_error(export_schedule(s,words[-(1:12),],path=tempfile()),"exactly one")
  expect_error(export_schedule(s,rbind(words,words),path=tempfile()),"exactly one")
  expect_error(export_schedule(s,transform(words,Group=1),"pcibex",tempfile()),"reserved")
  folder <- tempfile()
  m <- export_schedule(s,words,"pcibex",folder)
  table <- read(file.path(folder,"trials.csv"))
  expect_equal(unique(table$Group),m$group)
  expect_equal(table[names(rows)],rows)
  expect_true(any(grepl("trial_id",readLines(file.path(folder,"template.js")))))
  ss <- generate_design_schedule(design_crossed(list(task=c("a","b"))),8,12)
  out <- tempfile()
  by_list <- export_schedule(ss,words,"csv",out,"list")
  expect_equal(length(unique(by_list$file)),2L)
  z <- read(file.path(out,by_list$file[2]))
  expect_false(any(c("subj_id","trial_id") %in% names(z)))
  expect_equal(z$cell_id,subset(ss$trials,subj_id==2)$cell_id)
})

test_that("jsPsych timeline variables preserve numbers, Unicode and trial order", {
  skip_if_not_installed("jsonlite")
  d <- design_crossed(list(task=c("a","b")),order_seed=21)
  s <- generate_design_schedule(d,6,10)
  folder <- tempfile()
  words <- data.frame(item_id=1:10,stimulus=paste0("\u8a9e",1:10))
  m <- export_schedule(s,words,"jspsych",folder)
  node <- jsonlite::read_json(file.path(folder,m$file[2]))[[1]]
  expect_identical(node$timeline[[1]]$type,"html-keyboard-response")
  expect_identical(node$randomize_order,FALSE)
  rows <- do.call(rbind,lapply(node$timeline_variables,as.data.frame))
  expect_equal(rows$trial_id,11:20)
  expect_equal(rows$stimulus,words$stimulus[rows$item_id])
  expect_true(file.exists(file.path(folder,"timeline.js")))
})

test_that("schedule identity binds analysis to the presented allocation and waves", {
  plan <- function(seed) {
    d <- design_crossed(list(task=c("A","B")), order_seed=seed)
    g <- calibrate_dgp(d,c(.35,.65),subj_sd=.5,item_sd=.45)
    evaluate_sequential_design(specify_target(g,"task","pp",prob_se_method="joint_delta"),
                               c(16,32),12,nsim=1,seed=47,spending="equal")
  }
  a <- plan(1)
  b <- plan(2)
  expect_false(identical(a$schedule$schedule_id,b$schedule$schedule_id))
  expect_identical(a$schedule$trials$trial_id,b$schedule$trials$trial_id)
  set.seed(70)
  y <- subset(simulate_dgp_data(a$spec$dgp,a$schedule),first_look==1)
  z <- y[c("schedule_id","trial_id","y")]
  expect_equal(analyze_sequential_look(a,1,z),analyze_sequential_look(a,1,y))
  expect_error(analyze_sequential_look(a,1,z[-1]),"schedule_id")
  expect_error(analyze_sequential_look(b,1,z),"schedule_id")
  a$schedule$trials$cell_id[1] <- 3L
  expect_error(analyze_sequential_look(a,1,z),"assignments changed")
  expect_error(export_schedule(a$schedule,path=tempfile(),look=1),"assignments changed")
})

test_that("each export releases only this wave, including new and returning slots", {
  d <- design_crossed(list(task=c("A","B")),order_seed=3)
  g <- calibrate_dgp(d,c(.4,.6),subj_sd=.5,item_sd=.5)
  p <- evaluate_sequential_design(specify_target(g,"task"),c(8,12,16),c(4,8,8),nsim=2)
  s <- p$schedule
  expect_error(export_schedule(s,path=tempfile()),"look")
  expect_error(export_schedule(s,path=tempfile(),look=4),"Unknown")
  for (type in c("psychopy","pcibex",if (requireNamespace("jsonlite",quietly=TRUE)) "jspsych")) {
    all_ids <- integer(0)
    for (k in 1:3) {
      folder <- tempfile()
      m <- export_schedule(s,format=type,path=folder,look=k)
      expect_true(all(m$schedule_id == s$schedule_id & m$first_look == k))
      if (k==3L) expect_equal(m$subj_id,13:16)
      rows <- do.call(rbind,lapply(file.path(folder,unique(m$file)),function(f) {
        if (type!="jspsych") return(read.csv(f))
        node <- jsonlite::read_json(f)[[1]]
        do.call(rbind,lapply(node$timeline_variables,as.data.frame))
      }))
      expect_true(all(rows$schedule_id==s$schedule_id & rows$first_look==k))
      expect_equal(rows$trial_id,s$trials$trial_id[s$trials$first_look==k])
      all_ids <- c(all_ids,rows$trial_id)
      if (k==2L) {
        expect_equal(as.integer(table(rows$subj_id)),c(rep(4L,8),rep(8L,4)))
        expect_true(all(rows$item_id[rows$subj_id<=8] > 4))
      }
      if (type=="pcibex") expect_true(any(grepl("schedule_id",readLines(file.path(folder,"template.js")))))
    }
    expect_equal(sort(all_ids),sort(s$trials$trial_id))
  }
})
