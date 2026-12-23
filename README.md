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
| Published coefficients, binary pilot responses or a fitted model | Use `dgp_from()` with `from = "parameters"`, `"pilot"` or `"fit"`. The pilot route fits a new model. |
| Candidate participant and item counts | Define the comparison with `specify_target()`, compare candidates with `optimize_sample_size()` and check one with `validate_design_point()`. |
| A Rasch calibration study | Use `plan_rasch()` with `bank = "fixed"` for the same items or `"sampled"` for new items. |

## Installation

These examples use **glmmplanr 0.2.0**. To install from a downloaded
source archive, start R in its directory. You will need the package
dependencies and a C++ compiler.

```r
install.packages("glmmplanr_0.2.0.tar.gz", repos = NULL, type = "source")
packageVersion("glmmplanr")
```

**Upgrading from 0.1.3 or earlier?** Check the [migration guide](inst/migration.md)
before reusing a plan. A scalar slope ratio now scales each intercept SD,
and independent checks use separate random streams. The installed guide
is available with `file.show(system.file("migration.md", package = "glmmplanr"))`.

## Getting started

Suppose participants complete a three-choice vocabulary test (`chance = 1/3`) in a counterbalanced within-participant, within-item Latin-square design comparing `incidental` and `instruction` conditions. We expect population-averaged accuracies of 60% and 70% (+10 percentage points) and want at least 80% power.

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

spec <- specify_target(
  dgp,
  effect         = "learning",
  scale          = "pp",
  minimum        = c(detection = 0.80),
  prob_se_method = "joint_delta",
  engine         = "bayes_laplace",
  analysis_re    = "intercept_only"
)

print(spec)
schedule <- generate_design_schedule(des, n_subj = 48, n_item = 24)
print(schedule)

pairs <- data.frame(n_subj = c(48, 72), n_item = c(24, 16))
summary(des, allocations = pairs)
plan <- optimize_sample_size(
  spec,
  allocations  = pairs,
  nsim_final   = 40L,
  workers      = 1L,
  seed         = 417L,
  verbose      = FALSE,
  control      = plan_control(stage = "search", nsim_sensitivity = 0L)
)

as.data.frame(plan)[c("n_subj", "n_item", "power", "power_mc_lo", "power_mc_hi", "decision_status")]
```

Both pairs require 1,152 responses. With only 40 replications per pair,
Monte Carlo intervals can be wide. The lower bound must reach 80% for a
power target to pass. An upper bound below 80% indicates a failure.
An interval straddling 80% leaves the decision open. Failed fits count
as non-detections by default.

### Confirm a candidate

Use a fresh seed and more simulations under both the null and the planned effect. This example checks 48 participants and 24 items against explicit limits on valid fits, coverage and false positives.

```r
check <- validate_design_point(
  spec,
  n_subj = 48,
  n_item = 24,
  nsim   = 500L,
  seed   = 1301L,
  limits = c(min_valid_rate = 0.90, min_coverage = 0.925, max_null_detection = 0.075)
)
print(check)
summary(check)[c("decision", "reason", "next_step")]
```

Read the **overall decision** first. Even when power passes, the
false-positive rate or coverage can still be uncertain. If the result is
`hold`, read the reason before changing the sample size. If you change the
selected design, use a fresh seed for the next independent check.

These probabilities and decision limits are illustrative. The example
assumes equal treatment effects across participants and items on the logit
scale. To assess variation in the effect, specify nonzero slope SDs during
calibration and choose `analysis_re = "match_dgp"` when setting the target.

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
* **Sequential study** covers trial order, schedule export and interim decisions.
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
