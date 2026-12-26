#' @title Start Here for a Vocabulary Test with One Final Analysis
#' @description
#' How many learners and words do you need to detect a gain from 60% to
#' 70% correct? After loading the package, run `example("glmmplanr")`.
#' Before recruitment, plan a three-choice test with **one final analysis**
#' comparing instruction with incidental learning. Compare two allocations
#' of 1,152 responses and check which fits a 48-learner recruitment limit.
#'
#' **Checking one allocation?** Run `example("validate_design_point")`.
#' It starts with ranges of accuracy across people and words and checks
#' the number of responses per learner before fitting. You can skip the
#' search when you already know the participant and item counts.
#'
#' **Planning interim analyses?** If you might stop recruitment early,
#' see `vignette("sequential-word-learning", package = "glmmplanr")`.
#' That study compares retrieval practice with restudy and requires both
#' detection and precision at the same analysis.
#'
#' @details
#' The package plans studies with binary responses using generalized
#' linear mixed models (GLMMs) that account for differences among
#' participants and items.
#'
#' **Start with the information you have**
#'
#' * Expected accuracy in each condition. Use [design_crossed()] to say
#'   who sees which items and [calibrate_dgp()] to specify the probabilities.
#'   A data-generating process (DGP) is the model used to simulate responses.
#' * Published coefficients, pilot trials or a fitted model. Use
#'   [dgp_from_parameters()], [dgp_from_pilot()] or [dgp_from_fit()],
#'   respectively. See [dgp_from()] to compare their arguments.
#'   Use [check_dgp()] to inspect the implied probabilities.
#' * A Rasch calibration question. See [plan_rasch()] for a fixed bank or
#'   a sample of new items.
#'
#' **Decide what the evidence supports**
#'
#' Power is the chance of detecting the planned effect when it is present.
#' A false positive is a detection when the true effect is zero.
#' Coverage is the proportion of valid study intervals containing the
#' true effect. By default, a failed fit counts as a missed detection and
#' contributes no interval to coverage. Report the valid fraction too.
#' Monte Carlo intervals show how precisely the simulation estimates a rate.
#'
#' 1. Use [specify_target()] to state the comparison, scale and goal.
#'    Print it to check the sign and the assumptions.
#' 2. If choosing among allocations, use [optimize_sample_size()].
#'    A search pass concerns the specified target only.
#' 3. Choose validation limits in advance. Run [validate_design_point()]
#'    with a fresh seed. Read the overall decision before recommending
#'    recruitment. A hold can reflect uncertainty in the simulation itself.
#'
#' **Reporting a decision**
#'
#' Use `summary(check)$decision` in tables and [report_plan()] on the
#' complete check for text. Regenerate both from the current result
#' when the study or limits change. A search result alone cannot tell
#' you whether the validation limits were met.
#'
#' For a range of plausible effects, see the experimental [plan_effect_range()].
#' For worked examples, see `vignette("planning-workflows", package = "glmmplanr")`.
#' For the evidence behind each method, see
#' `vignette("validation-and-scope", package = "glmmplanr")`.
#'
#' @references
#' Westfall et al. (2014), \doi{10.1037/xge0000014}.
#' De Boeck et al. (2011), \doi{10.18637/jss.v039.i12}.
#' Morris et al. (2019), \doi{10.1002/sim.8086}.
#'
#' @examples
#' # One final analysis of instruction versus incidental learning.
#' # Can we detect a 10-point gain if we can recruit at most 48 learners?
#' max_learners <- 48L
#' # Both options require 1,152 responses. Each learner answers each word once.
#' des <- design_crossed(list(learning = c("incidental", "instruction")),
#'                       allocation = "latin_square")
#' allocations <- data.frame(n_subj = c(48, 72), n_item = c(24, 16))
#' burden <- summary(des, allocations = allocations)
#' burden[c("n_subj", "n_item", "trials_per_subject", "scheduled")]
#' eligible <- subset(burden, n_subj <= max_learners)
#' eligible[c("n_subj", "n_item", "trials_per_subject")]
#' # If there is also a 20-question limit, check both constraints together.
#' subset(eligible, trials_per_subject <= 20, select = c(n_subj, n_item))
#' # An empty table means neither option meets both limits.
#'
#' # Assume a fixed one-third guessing floor. Three options alone do not imply it.
#' # The effect is constant on the adjusted logit scale in this example.
#' dgp <- calibrate_dgp(des, c(incidental = .60, instruction = .70),
#'                      chance = 1/3, subj_sd = .8, item_sd = .6,
#'                      slope_sd_ratio = 0)
#' predict(dgp)
#'
#' # Instruction minus incidental learning, in percentage points.
#' spec <- specify_target(dgp, "learning", scale = "pp",
#'                        minimum = c(detection = .80),
#'                        prob_se_method = "joint_delta")
#' print(spec)
#'
#' # A short search checks the 80% power target only.
#' plan <- optimize_sample_size(
#'   spec, allocations = allocations, nsim_final = 40L, seed = 417L,
#'   workers = 1L, verbose = FALSE,
#'   control = plan_control(stage = "search", nsim_sensitivity = 0L)
#' )
#' candidates <- as.data.frame(plan)
#' with(candidates, data.frame(n_subj, n_item, power, power_mc_lo, power_mc_hi,
#'                             search_target = decision_status))
#'
#' # For the recruitment limit alone, check the only eligible pair.
#' # Set the limits and simulation count before checking. Use a fresh seed.
#' if (nrow(eligible) == 0L) stop("Neither option fits the recruitment limit.")
#' if (nrow(eligible) > 1L) stop("Choose one feasible pair to check first.")
#' # Preview a larger check. The short run below only illustrates the output.
#' summary(spec, nsim = 500L)
#' # Choose the count for a real study from the required Monte Carlo precision.
#' check <- validate_design_point(
#'   spec, n_subj = eligible$n_subj, n_item = eligible$n_item,
#'   nsim = 16L, seed = 1302L,
#'   limits = c(min_valid_rate = .90, min_coverage = .925,
#'              max_null_detection = .075)
#' )
#' print(check)
#' # Read the overall decision from the current result, even after changing inputs.
#' review <- summary(check)
#' review[c("n_subj", "n_item", "target_status", "decision", "reason")]
#' writeLines(strwrap(review$next_step, width = 72))
#' # Generate the methods and decision text directly from the check.
#' study_report <- report_plan(check, print_output = FALSE)
#' # Use writeLines(study_report) to read the full report.
#' # A power target can pass while the false-positive rate remains uncertain.
#' # Check plausible variation in effects across learners and words, too.
#' @keywords package
#' @useDynLib glmmplanr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom rlang .data
"_PACKAGE"

utils::globalVariables("p")
