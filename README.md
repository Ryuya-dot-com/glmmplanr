# glmmplanr

[![R-CMD-check](https://github.com/Ryuya-dot-com/glmmplanr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Ryuya-dot-com/glmmplanr/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-0284c7.svg)](https://github.com/Ryuya-dot-com/glmmplanr/blob/main/LICENSE.md)
[![R >= 4.1.0](https://img.shields.io/badge/R-%3E%3D%204.1.0-276DC3.svg)](https://www.r-project.org/)

How many people should you recruit, and how many items should each person
answer? In a vocabulary study, 48 learners answering 24 words and 72 learners
answering 16 words both give 1,152 responses. They can differ in power,
precision and the time each learner needs.

`glmmplanr` compares participant and item counts for binary responses using
crossed generalized linear mixed models (GLMMs) and Rasch models. You can
start with expected probabilities, published coefficients or pilot data.

## Choose a starting point

| What you have | Where to start |
|---|---|
| Assumed accuracy in each condition | Define the allocation with `design_crossed()`, then use `calibrate_dgp()`. |
| One fixed allocation | Run `example("validate_design_point")` to check it directly. |
| Published model coefficients | Use `dgp_from_parameters()` with the original coding. |
| Individual pilot responses | Use `dgp_from_pilot()` to fit participant and item intercepts. |
| A fitted model | Use `dgp_from_fit()` to retain its supported random effects. |
| Candidate participant and item counts | Define the comparison with `specify_target()`, compare candidates with `optimize_sample_size()` and check one with `validate_design_point()`. |
| Power and accuracy of random intercept-slope correlations | Use `optimize_correlation()` with `max_responses` for a workload cap. Add `repetition_process()` for learning, fatigue and previous responses. |
| A Rasch calibration study | Use `plan_rasch()` with `bank = "fixed"` for the same items or `"sampled"` for new items. |

## Installation

These examples use **glmmplanr 0.2.0**. To install from a downloaded
source archive, start R in its directory. You will need the package
dependencies and a C++ compiler.

```r
install.packages("glmmplanr_0.2.0.tar.gz", repos = NULL, type = "source")
packageVersion("glmmplanr")
```

**Reusing an earlier build, including one labelled 0.2.0?** Check the [migration guide](inst/migration.md)
before reusing a plan. A scalar slope ratio now scales each intercept SD,
and independent checks use separate random streams. The installed guide
is available with `file.show(system.file("migration.md", package = "glmmplanr"))`.

## Getting started with one final analysis

**Already know your sample size?** After `library(glmmplanr)`, run
`example("validate_design_point")` for a 16-replication demonstration.
The [one-allocation script](inst/examples/one-allocation.R) checks the same
48 learners and 24 words with 500 simulations per condition and a fresh seed.
Choose the simulation count for the precision your study needs.
Look at the number of presentations per word first. In this two-condition
study, `"latin_square"` gives each
learner 24 trials and `"crossed"` gives 48.

The script assumes ranges of accuracy across learners and words. Their
widths on the guessing-adjusted logit scale set the two intercept SDs.
The endpoints can shift when matching the average accuracy in each
condition. The comparison below uses different, directly specified SDs.

**Choosing between allocations?** Before recruitment, run
`example("glmmplanr")` to plan **one final analysis** comparing
instruction with incidental learning.
Use `?glmmplanr` to choose a starting point for your own data.

If your protocol allows early stopping, open
`vignette("sequential-word-learning", package = "glmmplanr")`.
That example compares retrieval practice with restudy at three planned
analyses. Both examples use 60% and 70%, with different assumptions and
decision rules.

Would a three-choice vocabulary test detect a gain from 60% to 70% correct?
We want at least 80% power for a difference of **10 percentage points** averaged
over learners and words. Each learner answers each word once. Conditions
rotate across learners and words.

**Check the assumptions first.** We assume a guessing floor of one third.
The number of choices alone does not establish this floor. We also
assume a constant effect on the guessing-adjusted logit scale. If some learners
or words benefit more than others, repeat the check with plausible random
slopes. The example values illustrate the calculation.

Name the probabilities using `des$cells$cell_name`. A spreadsheet's row and
column order can differ from the design order. Inspect `predict(dgp)` before
choosing a target.

```r
library(glmmplanr)

des <- design_crossed(
  factors    = list(learning = c("incidental", "instruction")),
  allocation = "latin_square"
)

dgp <- calibrate_dgp(
  des,
  cell_probs     = c(incidental = 0.60, instruction = 0.70),
  chance         = 1 / 3,
  subj_sd        = 0.8,
  item_sd        = 0.6,
  slope_sd_ratio = 0
)
predict(dgp)

spec <- specify_target(
  dgp,
  effect         = "learning",
  scale          = "pp",
  minimum        = c(detection = 0.80),
  prob_se_method = "joint_delta"
)

print(spec)
schedule <- generate_design_schedule(des, n_subj = 48, n_item = 24)
print(schedule)

pairs <- data.frame(n_subj = c(48, 72), n_item = c(24, 16))
burden <- summary(des, allocations = pairs)
burden[c("n_subj", "n_item", "trials_per_subject", "scheduled")]
plan <- optimize_sample_size(
  spec,
  allocations  = pairs,
  nsim_final   = 40L,
  workers      = 1L,
  seed         = 417L,
  verbose      = FALSE,
  control      = plan_control(stage = "search", nsim_sensitivity = 0L)
)

candidates <- as.data.frame(plan)
with(candidates, data.frame(n_subj, n_item, power, power_mc_lo, power_mc_hi,
                            search_target = decision_status))
```

A **pass** here means the candidate reached the search target. Before
recruitment, check false positives, coverage and the frequency of valid fits.

Both pairs require 1,152 responses. With only 40 replications per pair,
Monte Carlo intervals can be wide. The lower bound must reach 80% for a
power target to pass. An upper bound below 80% indicates a failure.
An interval straddling 80% leaves the decision open. Failed fits count
as non-detections by default. Coverage uses only valid study intervals.
The Wilson intervals here measure simulation uncertainty in the rates.
They are separate from the interval for the learning effect in each study.

### Confirm a candidate

Suppose recruitment is capped at 48 learners. We check the feasible
48-by-24 allocation with a fresh seed. Set the limits and simulation budget
in advance. At 500 simulations per condition this check attempts 1,000
studies. Give `summary()` a positive count per condition to estimate
the workload. It fits no models.

Here `prob_se_method = "joint_delta"` uses an approximation. The default
bootstrap for a marginal difference can require 99,000 extra fits for
these 1,000 studies. Set the method in `specify_target()` and the number
of draws in `plan_control(stage = "target", prob_boot = 99L)`.
Check coverage and false positives for the analysis you intend to use.

For a long check with built-in simulations and a native or lme4 engine,
add `workers = 2L` to `validate_design_point()`. Each worker needs memory
for its own model. Leave the default of one for short checks or when
running several designs in parallel. Native engines also support
`checkpoint` for resuming a fixed run with the same seed and settings.

```r
summary(spec, nsim = 500L)
check <- validate_design_point(
  spec,
  n_subj = 48,
  n_item = 24,
  nsim   = 500L,
  seed   = 1301L,
  limits = c(min_valid_rate = 0.90, min_coverage = 0.925, max_null_detection = 0.075)
)
print(check)
review <- summary(check)
review[c("n_subj", "n_item", "target_status", "decision", "reason")]
writeLines(strwrap(review$next_step, width = 72))
study_report <- report_plan(check, print_output = FALSE)
```

Read the **overall decision** in `review$decision` first. The
`target_status` column only addresses the planned target.

| What needs checking? | Rule in this example |
|---|---|
| Can the model return usable estimates? | At least 90% of fits must be valid in each condition. |
| Do the intervals cover the true effect often enough? | Among valid intervals under the planned effect, the lower Monte Carlo bound for coverage must reach 92.5%. |
| Are false positives sufficiently rare? | Under a zero effect, the upper Monte Carlo bound for detection must be at most 7.5%. |

Use `writeLines(study_report)` to read the methods, limits and conclusion.
Regenerate the report from the complete check whenever you rerun it.
Check recruitment and workload separately. A cap of 48 learners and
20 questions per learner would exclude both options.

* **hold** — If the false-positive interval crosses 7.5%, increasing the
  number of learners will not resolve simulation uncertainty. Keep the
  allocation fixed and plan one independent check at the precision you need.
  Increasing the simulation budget narrows Monte Carlo intervals. Repeating
  checks until one passes can mislead.
* **revise** — Inspect the failed check. Poor coverage calls for reviewing
  the model. Insufficient power may call for a different allocation.
* **meets_limits** — Check feasibility and the remaining assumptions before
  committing to recruitment.

To assess variation, repeat the calculation with a nonzero `slope_sd_ratio`
supported by prior evidence. The default `analysis_re = "match_dgp"` adapts
the analysis to the simulated slopes. If the planned analysis uses only
random intercepts, explicitly keep `analysis_re = "intercept_only"` when
testing its sensitivity to unmodelled slopes.

For a long check, add `verbose = TRUE` and `checkpoint = "check-48-24"`.
Repeat the same call to resume. A new independent check needs a new seed
and a new directory. See `?validate_design_point` for supported engines.

### Explore a range of sample sizes

[Rotate the 3D power surface](https://ryuya-dot-com.github.io/glmmplanr/power.html)
to see how power changes with participant and item counts in a three-choice vocabulary task.
For a search over `n_subj_range` and `n_item_range`, use
`plot(range_plan, type = "surface3d")` with **plotly** installed.
The surface predicts values between simulated designs. Hover over a grid
point to check whether it was simulated. The black line marks the predicted
target crossing. Confirm a candidate independently before choosing it.
For the two specific pairs above, use `plot(plan)` to compare their intervals.

## Workflows and documentation

Open the tutorials bundled with your installed version.

```r
vignette("planning-workflows", package = "glmmplanr")
vignette("sequential-word-learning", package = "glmmplanr")
vignette("validation-and-scope", package = "glmmplanr")
browseURL(system.file("gallery", "index.html", package = "glmmplanr"))
```

* **Planning workflows** covers reported estimates, pilot data, item banks and independent studies.
* **Interim analyses and early stopping** covers trial order, schedule export and cumulative decisions.
* **Validation and scope** explains the numerical checks and limits of the estimators.

For observed responses, use `?check_influence` to assess the impact of
omitting a participant or item and `?check_robustness` to compare analyses.

## Citation

Run `citation("glmmplanr")` in the environment used for the analysis.
Report the version, design assumptions, seeds and decision criteria
alongside the planned numbers of participants and items.

Key methodological references implemented in the package include Westfall, Kenny, and Judd (2014, <https://doi.org/10.1037/xge0000014>), De Boeck et al. (2011, <https://doi.org/10.18637/jss.v039.i12>), and Morris, White, and Crowther (2019, <https://doi.org/10.1002/sim.8086>).

## License

MIT License. See [LICENSE.md](https://github.com/Ryuya-dot-com/glmmplanr/blob/main/LICENSE.md).
