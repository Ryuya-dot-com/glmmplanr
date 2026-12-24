library(glmmplanr)

# Will 48 learners answering 24 words each be enough for a single final analysis?
# Illustrative three-choice test. Each learner sees each word once.
learners <- 48L
words <- 24L
accuracy <- c(incidental = .60, instruction = .70)
per_condition <- 500L
limits <- c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075)

des <- design_crossed(list(learning = names(accuracy)), allocation = "latin_square")
schedule <- generate_design_schedule(des, n_subj = learners, n_item = words)
print(schedule)
if (schedule$trials_per_pair != 1L || schedule$n_trials_scheduled != learners * words)
  stop("This example requires one response per learner and word. Check the allocation.")

# These values illustrate a fixed guessing floor of one third.
# The widths of the two assumed 95% ranges set variation across learners and words.
# Endpoints may shift when matching the average accuracies. The effect is assumed
# constant on the adjusted logit scale. Check plausible variation before recruitment.
dgp <- calibrate_dgp(des, cell_probs = accuracy, chance = 1/3,
                       subj_prob_range = c(.40, .80), item_prob_range = c(.45, .75),
                       slope_sd_ratio = 0)
spec <- specify_target(dgp, "learning", scale = "pp",
                         minimum = c(detection = .80), prob_se_method = "joint_delta")
print(spec)
print(summary(spec, nsim = per_condition))

# Stop here to preview the work. The remaining lines run a fixed-design check.
# Use a fresh seed for a prespecified check and keep the decision limits fixed.
check <- validate_design_point(spec, n_subj = learners, n_item = words,
                               nsim = per_condition, seed = 31071L, limits = limits)
print(check)
review <- summary(check)
review[c("target_status", "decision", "reason")]
# If simulation uncertainty alone causes a hold, keep this allocation fixed.
# Plan one more precise independent check before drawing a conclusion.
study_report <- report_plan(check, print_output = FALSE)
