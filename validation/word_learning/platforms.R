# In an isolated test directory, run with "prepare" before the two platform
# drivers and "check" afterwards. Use the installed source package.
library(glmmplanr)
mode <- match.arg(commandArgs(TRUE)[1], c("prepare","check"))
bank <- read.csv(system.file("examples","word_learning.csv",package="glmmplanr",mustWork=TRUE))
ref <- parameter_reference("3afc")
d <- design_crossed(list(method=c("restudy","retrieval")),order_seed=2026,
                    position_balance=TRUE,max_run=2,block_size=8)
g <- calibrate_dgp(d,c(.60,.70),chance=ref$chance,subj_sd=ref$subj_sd,item_sd=ref$item_sd,
                   corr_structure=0,trial_process=trial_process(linear=-.4,lapse=c(.01,.08)))
sp <- specify_target(g,"method",scale="pp",criterion="joint",power_min=.80,
                     ci_width=16,prob_se_method="joint_delta")
if (mode=="prepare") {
  plan <- evaluate_sequential_design(sp,c(16,32,48),24,nsim=1,seed=1202601)
  stopifnot(!file.exists("word-plan.rds"))
  saveRDS(plan,"word-plan.rds")
} else plan <- readRDS("word-plan.rds")
sim <- replay_sequential_study(plan,1)
stopifnot(identical(sim$history$decision,c("continue","success")))
stimuli <- data.frame(item_id=bank$item_id,stimulus=with(bank,
  sprintf("%s  |  1  %s  |  2  %s  |  3  %s",cue,option1,option2,option3)))
formats <- c("jspsych","pcibex","psychopy")
records <- list()
for (k in sim$history$look) {
  root <- paste0("wave-",k)
  obs <- subset(sim$responses,first_look==k)
  if (mode=="prepare") {
    for (f in formats) {
      m <- export_schedule(plan$schedule, stimuli, f, file.path(root,f), look=k,
                           response_keys=1:3)
      if (f=="pcibex") manifest <- m
    }
    # Only supplied to local test drivers. Never deploy this file.
    key <- bank$correct_response[match(obs$item_id,bank$item_id)]
    response <- ifelse(obs$y==1L,key,1L+key%%3L)
    expected <- data.frame(obs[c("subj_id","item_id","cell_id","trial_id",
      "trial_position","first_look","schedule_id")],
      counter=manifest$pcibex_counter[match(obs$subj_id,manifest$subj_id)],
      stimulus=stimuli$stimulus[obs$item_id],response=as.character(response))
    jsonlite::write_json(expected,file.path(root,"driver.json"),dataframe="rows")
  } else {
    for (f in formats) {
      path <- file.path(root,paste0(f,"-records.json"))
      wave <- jsonlite::read_json(path,simplifyVector=TRUE)
      stopifnot(nrow(wave)==nrow(obs),all(wave$trial_id==obs$trial_id))
      records[[f]] <- rbind(records[[f]],wave)
      scored <- score_schedule(plan$schedule,records[[f]],bank,look=k,response_keys=1:3)
      h <- analyze_sequential_look(plan,k,scored,seed=sim$analysis_seed)
      stopifnot(identical(scored$y,sim$responses$y[sim$responses$first_look<=k]),
                identical(h,sim$history[seq_len(k),,drop=FALSE]))
      cat(f, "look",k,"cumulative",nrow(scored),"correct",sum(scored$y),
          "estimate",h$estimate[k],"interval",h$lower[k],h$upper[k],h$decision[k],"\n")
    }
  }
}
