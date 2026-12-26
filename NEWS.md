# glmmplanr 0.2.0

## Accuracy and reproducibility

* Keep the requested estimator in observed influence and robustness checks.
  A numerical Laplace failure now remains visible even if Stan recovery
  was requested for simulated studies.
* Clarify the estimands, denominators and decision rules in the help pages
  and examples, including the assumptions behind fixed-bank calibration.

* For two fully observed fixed items, detect nested correct responses
  before fitting. Report an unbounded learner variance when the likelihood
  has no finite maximum. Keep incomplete forms on the estimation path.
* Use short runs to illustrate the validation output in the help pages.
  The editable one-allocation script retains 500 simulations per condition.

* Reject colliding coefficient names, repeated between-unit factors and
  schedules whose assignments or presentation order have changed.
* Check fixed-word interval precision separately from convergence of the
  point estimates. Refine integration for marginal contrasts and gradients
  even if a coarse rule matched every calibration probability.
* Reserve all potential verification decisions before applying Bonferroni
  adjustment in single-scenario Gaussian process searches.
* Treat detection at a zero population mean as Type I error in planned
  meta-analyses. Validate saved evidence for all validation plots.
* Respect the requested worker count when using a larger existing pool.

## Repeated presentations and participant workload

* Set `max_responses` in `optimize_correlation()` to exclude designs that
  require too many scheduled responses per participant.
* Add `repetition_process()` to generate and fit practice, condition-specific
  learning, position and decaying dependence on prior responses. Use
  `repeated_schedule()` for presentation and `fit_repeated_responses()`
  for the matching analysis of scored responses.

## Planning for random-effect correlations

* `optimize_correlation()` compares participants, items and repeated
  presentations. It requires power and accurate recovery of participant
  and item correlations, with simultaneous Monte Carlo bounds across
  candidate allocations and scenarios.

## Corrections to planning and fitting

* Evaluate small conditional likelihood gains directly for joint logit
  fits. This preserves convergence checks when repeated presentations
  make the total log likelihood too large to resolve a small change.

* Report scheduled covariance rank, numerical ML boundaries and outcomes
  of prespecified refits separately. A failed optimizer no longer triggers
  singularity handling. Native ML refits without correlations retain the
  boundary-capable joint solver when the primary model is maximal.
* Add optional Stan recovery for numerical regularized Laplace failures
  and an LKJ mode on the correlation matrix. Both are explicit analysis
  choices. Compare the complete policy on null and planned data.

* Fit covariance parameters and fixed effects together in native Laplace
  models with correlations or a guessing floor. Analytical SEs now include
  the full joint curvature and covariance cross terms. Recompute affected
  plans before extending them. Sparse data may yield fewer valid fits.

* Distinguish a model term from a different coefficient of the same name
  with `term=` and `column=`. An ambiguous name now stops the calculation.
* Native Laplace fits check the fixed-effect score after finding the
  conditional mode. Refit old native plans before adding replications.
* Conditional validation and alpha comparisons use the same minimum
  valid fraction in each condition.
* Exclusion regions account for lapses. Search checks scheduled targets
  before screening, and records inapplicable allocations separately.

## Planning a study

* Check one fixed allocation with `example("validate_design_point")`.
  The example uses ranges of accuracy across learners and words and
  checks how often each learner sees each word.
* Compare specific participant and item counts with
  `optimize_sample_size(allocations = ...)`. Check the number of distinct
  items and repetitions per person with `summary()` before simulating.
* Supply one named probability per condition. Use `predict(dgp)` to check
  the mapping. For a two-by-two interaction, print the target to compare
  the simple differences in accuracy with the logit interaction.
* Use `summary(spec, nsim = 500)` to estimate the workload for one
  validation. With the native Laplace engines, `checkpoint` lets you
  resume an interrupted simulation. For built-in simulations, both
  `validate_design_point()` and `evaluate_design_point()` accept
  `workers` for parallel replications with the native and lme4 engines.
  The default is one worker.
* Read the overall decision from `validate_design_point()` before recruiting.
  A design can reach its power target while the false-positive rate
  remains uncertain.
* Explore a range search with `plot(plan, type = "surface3d")`. The mesh
  shows predictions. Hover over a pair to check for simulation results.

## Moving from 0.1.3 or earlier

* Use `dgp_from_parameters()`, `dgp_from_pilot()` or `dgp_from_fit()`
  for argument completion. Each also has a mode in `dgp_from()`.
  Choose the study type with `evaluate_design(type = ...)`
  and the item population with `plan_rasch(bank = ...)`. See the
  [migration guide](inst/migration.md) for replacements and examples.
* A single `slope_sd_ratio` now multiplies each intercept standard
  deviation. Earlier versions used the ratio itself as the slope
  standard deviation. Check stored values before reusing a plan.
* Searches and independent checks now use separate random streams.
  A previous validation seed can give different results. At a true
  effect of zero, the detection rate measures false positives.
* Multi-scenario searches check allocation constraints across scenarios.
  Fixed-bank Rasch calculations refine the integration used for scores
  and account for dropout when every recruit must meet a scoring goal.
