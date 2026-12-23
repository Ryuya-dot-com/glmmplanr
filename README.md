# glmmplanr

[![R-CMD-check](https://github.com/Ryuya-dot-com/glmmplanr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Ryuya-dot-com/glmmplanr/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-0284c7.svg)](https://github.com/Ryuya-dot-com/glmmplanr/blob/main/LICENSE.md)
[![R >= 4.1.0](https://img.shields.io/badge/R-%3E%3D%204.1.0-276DC3.svg)](https://www.r-project.org/)

In studies with binary trial responses—such as yes/no judgments or forced-choice accuracy—statistical power and estimation precision depend separately on the number of participants and the number of items. Two designs with the same total trial count can differ substantially in recruitment effort, session length, and how well the estimated effect generalizes to new stimuli.

`glmmplanr` plans two-dimensional `(N_subj, N_item)` sample sizes for crossed generalized linear mixed models (GLMMs) and Rasch models. It translates expected marginal cell probabilities, published mixed-model coefficients, or pilot data into data-generating parameters while accounting for logistic non-collapsibility and fixed guessing asymptotes (`chance = 1/m`). Candidate allocations are compared by power, confidence-interval width, coverage, false-positive rate, and estimation failures, each reported with Monte Carlo uncertainty bounds.

Tutorials and interactive examples are available on the [companion website](https://ryuya-dot-com.github.io/glmmplanr/) and in the package vignettes.

## Installation

Install `glmmplanr` from R-universe and check the installed version. The grid search below uses the same inputs in versions 0.1.3 and 0.1.4. The independent check with explicit limits, planning from published coefficients or pilot fits, and the sequential tutorial require 0.1.3 or later.

```r
install.packages("glmmplanr", repos = c(
  "https://ryuya-dot-com.r-universe.dev",
  "https://cloud.r-project.org"
))
packageVersion("glmmplanr")

# Optional, for multi-study synthesis planning
install.packages("metafor")
```

Version 0.1.4 corrects how `calibrate_dgp()` applies a single `slope_sd_ratio`. A ratio of 0.30 with participant and item intercept SDs of 0.8 and 0.6 gives slope SDs of **0.24 and 0.18 logits**. Earlier versions used 0.30 for both. If you used a nonzero scalar ratio, check the stored SDs and rerun planning and validation under your intended assumptions. To retain the previous slopes in a two-condition design, supply `subj_sd = c(0.8, 0.30)` and `item_sd = c(0.6, 0.30)`.

Version 0.1.3 also resolves a line-search rounding issue on Linux ARM64 that could cause Laplace fits to fail under version 0.1.1 when almost all trials were answered correctly. When errors are rare, inspect valid-fit counts and interval coverage alongside convergence status.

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
  criterion      = "power",
  power_min      = 0.80,
  prob_se_method = "joint_delta",
  engine         = "bayes_laplace",
  analysis_re    = "intercept_only"
)

plan <- optimize_sample_size(
  spec,
  n_subj_range = c(24, 32, 48),
  n_item_range = c(12, 16, 24),
  method       = "grid",
  nsim_final   = 40L,
  workers      = 1L,
  seed         = 417L,
  verbose      = FALSE,
  control      = optimize_control(nsim_sensitivity = 0L)
)

as.data.frame(plan)[c("n_subj", "n_item", "power", "power_mc_lo", "power_mc_hi", "decision_status")]
```

Because this illustration uses only 40 replications per candidate, Monte Carlo intervals are wide. An allocation is marked `pass` when the lower confidence bound reaches 80%, `fail` when the upper bound falls below 80%, and `indeterminate` when the interval straddles the target. By default, failed fits remain in the denominator of `power` as non-detections rather than being discarded (`conditional_power` reports detection among converged fits only).

### Confirm a candidate with glmmplanr 0.1.3 or later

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
summary(check)
```

If random slopes may vary across participants or items, set nonzero `slope_sd_ratio` values with `analysis_re = "match_dgp"`, or compare misspecified analysis models with `stress_test_models()`. When random-effect standard deviations are not reported in prior work, `prob_range_to_sd()` converts plausible 95% accuracy ranges into logit-scale standard deviations.

## Workflows and documentation

Version 0.1.4 includes three tutorials and an offline gallery. Open them from R with the following commands.

```r
vignette("planning-workflows", package = "glmmplanr")
vignette("sequential-word-learning", package = "glmmplanr")
vignette("validation-and-scope", package = "glmmplanr")
browseURL(system.file("gallery", "index.html", package = "glmmplanr"))
```

* [Plan a study from published estimates or pilot data](https://ryuya-dot-com.github.io/glmmplanr/doc/planning-workflows.html). Start with reported means, GLMM coefficients or pilot responses. Compare allocations and verify a candidate independently.
* [Choose items and plan a set of studies](https://ryuya-dot-com.github.io/glmmplanr/doc/planning-workflows.html#item-pool). Explore short forms, fixed Rasch banks and analyses of independent studies.
* [Schedule trials and evaluate interim decisions](https://ryuya-dot-com.github.io/glmmplanr/doc/sequential-word-learning.html). Balance trial order, export files for jsPsych, PsychoPy or PCIbex, and assess stopping rules.
* **After data collection**, use `?check_influence` to examine the effect of omitting one participant or item, and `?check_robustness` to compare prespecified analyses of the same responses.
* [Review statistical validation and scope](https://ryuya-dot-com.github.io/glmmplanr/doc/validation-and-scope.html). Compare the estimators with other R implementations and check when results may be unreliable.

## Citation

To cite `glmmplanr` in publications, run `citation("glmmplanr")`:

> Komuro, R. (2026). *glmmplanr: Two-Dimensional Sample Size Planning for Crossed Binary GLMMs*. R package version 0.1.4. <https://github.com/Ryuya-dot-com/glmmplanr>

Key methodological references implemented in the package include Westfall, Kenny, and Judd (2014, <https://doi.org/10.1037/xge0000014>), De Boeck et al. (2011, <https://doi.org/10.18637/jss.v039.i12>), and Morris, White, and Crowther (2019, <https://doi.org/10.1002/sim.8086>).

## License

MIT License. See [LICENSE.md](https://github.com/Ryuya-dot-com/glmmplanr/blob/main/LICENSE.md).
