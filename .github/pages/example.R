# Reproduce the power surface in the online gallery with glmmplanr 0.2.0 and plotly.
library(glmmplanr)
stopifnot(packageVersion("glmmplanr") == "0.2.0")
des <- design_crossed(list(learning = c("incidental", "instruction")))
g <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
                   chance = 1/3, subj_sd = .8, item_sd = .6,
                   slope_sd_ratio = .35, corr_structure = .2)
spec <- specify_target(g, "learning", "pp", minimum = c(detection = .80),
                       analysis_re = "match_dgp", prob_se_method = "joint_delta")
plan <- optimize_sample_size(
  spec, n_subj_range = seq(16, 96, 4), n_item_range = seq(8, 48, 2),
  method = "surrogate_gp", nsim_final = 400L, seed = 241221L, workers = 1L,
  verbose = FALSE, control = plan_control(stage = "search", n_eval_init = 32L,
    n_eval_adapt = 12L, nsim_init = 80L, n_verify = 8L,
    early_stop = FALSE, nsim_topup = 0L, nsim_sensitivity = 0L)
)
plot(plan, type = "surface3d")
