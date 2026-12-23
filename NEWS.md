# glmmplanr 0.1.0

* Initial submission. Examples use one worker.
* Accept L'Ecuyer-CMRG states that include the binomial generator code
  on R versions that support it. Repeated stream states are still rejected.
* Exclude unattainable all-person Rasch targets under participant dropout.
  Keep simulated counts and intervals visible.
* Use the evaluated scenarios to determine eligible designs, trial counts
  and plot reference lines. Report the highest false positive rate when
  all effects are zero. Warn about extra trials from custom generators.
* Display false positives separately from power, including across scenarios.
  Explain failed valid-fit requirements in reports and tables.
* Recheck saved targets before re-ranking or adding simulations. Align the
  interactive example with the R selection rules for tied trial counts.
* Refine fixed-bank MML integration and check individual posterior scores.
  Unstable fits count as misses. Clarify all-person targets under dropout.
* Check ROPE bounds in every scenario and reject zero-effect power searches.
  Report the actual Monte Carlo confidence levels used for decisions.
* Reject duplicate replication states. Separate fixed-design validation from
  search streams. Validation results from previous seeds can change.
* Match planning plots and summaries to the chosen success criterion.
  Show a selected design only when it meets the target. Clarify validation
  column names, allocation bounds and the denominator for fixed-bank precision.
* Apply scalar slope ratios to each intercept SD and preserve the original
  SDs of archived examples explicitly. Improve numerical stability near
  high guessing floors.
* Check supplied interval widths and require a meaningful region for ROPE
  exclusion. Clarify list balancing, logit coefficients, probability contrasts,
  and independent checks after sample size selection.
* Declarative two-dimensional experimental and assessment design specifications
  for crossed participant-by-item (`design_crossed()`) and passage/testlet-nested
  (`design_testlet()`) binary response studies, including Latin-square,
  between-within, and incomplete-block (`items_per_subject`) schedules with
  separate trial-level attrition and participant dropout.
* One-dimensional Gauss-Hermite quadrature calibration (`calibrate_dgp()`,
  `cell_probs_from_diffs()`, `check_dgp()`) mapping population-averaged
  condition probabilities and $m$-AFC guessing asymptotes (`chance`) to
  conditional GLMM parameters.
* Target and precision specification (`specify_target()`, `target_control()`)
  on percentage-point (`"pp"`), probability (`"prob"`), or conditional logit
  (`"logit"`) scales across power, confidence-interval width (AIPE),
  combined/joint detection-and-width, and ROPE criteria.
* Pareto-optimal `(N_subj x N_item)` sample size planning
  (`optimize_sample_size()`, `switch_preference()`, `topup_verification()`,
  `scenario_dgps()`) using Universal Kriging monotone Gaussian process
  surrogates, compiled `RcppEigen` Laplace estimation (`bayes_laplace`,
  `cpp_laplace`), C++ batch parametric bootstrap standard errors, Wilson Monte
  Carlo uncertainty intervals, and optional `mirai` parallel workers.
* Fixed-design verification and diagnostics (`evaluate_design_point()`,
  `validate_design_point()`, `response_patterns()`) plus optional external
  backend cross-checks (`lme4`, `glmmTMB`, and Stan HMC via `cmdstanr` or
  `rstan`).
* Random-item (`plan_rasch_precision()`) and fixed-item-bank
  (`plan_rasch_fixed_bank()`) Rasch parameter recovery planning, along with
  `ggplot2` visualizations (`plot()`), `gt` summary tables (`as_gt()`),
  data-frame export (`as.data.frame()`), and English methods summaries
  (`report_plan()`).
