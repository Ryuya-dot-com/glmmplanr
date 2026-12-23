# glmmplanr 0.1.4

* `calibrate_dgp()` now multiplies a single `slope_sd_ratio` by each
  intercept SD. Recheck plans made with nonzero scalar ratios. Archived
  examples specify their original slope SDs directly.
* Validation and search now use separate random streams. Repeating an
  earlier validation seed can change the results. Duplicate states are
  rejected, and states generated with the binomial RNG code in R-devel
  are supported on R versions that recognize it.
* Power searches reject zero effects. Plots and reports distinguish
  power from false positives and show which targets were checked.
  Only confirmed designs receive a selection marker. Re-ranking and
  additional simulations check the targets in saved plans first.
* Multi-scenario searches use the balance requirements and trial counts
  of the scenarios being evaluated. Interval widths and exclusion regions
  are checked on the requested scale. Custom data generators warn when
  a response occurs more often than scheduled.
* Fixed-bank Rasch estimates use refined numerical integration. An
  all-recruit scoring target fails when the probability of retaining
  everyone is below the requested assurance.
* The examples and gallery use one worker. Longer searches show progress
  when `verbose = TRUE`.

# glmmplanr 0.1.3

## Choosing participants and items

* Use `dgp_from_parameters()` to turn a published GLMM into predicted cell
  probabilities, or `dgp_from_pilot()` and `dgp_from_fit()` to start with
  pilot data. Keep the fitted values alongside any replacement assumptions
  and record their `source`. Use `study_reference()` for published models and
  `parameter_reference()` for estimates from five public datasets.
* In `scenario_dgps()`, `effect_multiplier` scales a conditional coefficient.
  Use `effect_diffs_pp` to set a marginal difference in percentage points.
* The experimental `plan_effect_range()` compares allocations across
  plausible differences for detection, equivalence or both. Preview the
  simulation budget with `stage = "preview"`. For independent verification,
  specify the relevant test levels and `max_error`. Otherwise the default
  call stops after screening. Use `screen_effect_range()` and
  `verify_effect_range()` to run the two steps separately.
* Use `summary(plan, details = TRUE)` to see the counts and Monte Carlo
  bounds behind an effect-range decision. `report_plan()` explains failed
  or unresolved checks, identifies insufficient simulation budgets and
  lists confirmed allocations tied for the fewest trials. The default
  summary retains its previous format.
* `validate_design_point()` saves the specification and seed. Set `limits`
  to check the valid-fit rate, coverage and false positives where applicable.
  Plot one rate at a time with `metric`. For fixed-size power targets,
  `keep_estimates = TRUE` enables exploratory comparisons of significance
  levels with `compare_alpha()`. The estimation interval stays fixed.

## Scheduling trials and planning interim analyses

* `design_crossed()` can balance positions across complete sets of lists
  and first-order transitions across two complementary lists. `check_order()`
  summarizes starts, positions and transitions. Use `trial_process()` to
  assess practice, fatigue, lapses and carryover when the fitted model
  omits these effects.
* `export_schedule()` prepares trial files for jsPsych, PsychoPy, PCIbex
  or CSV. `score_schedule()` checks assignments and uses a separate answer
  key. For a study with several interim analyses, specify `look` on export.
  **Before data collection**, regenerate schedules missing `schedule_id`
  or `trial_id`. Keep both identifiers with the observed responses.
* `evaluate_sequential_design()` simulates cumulative analyses with
  prespecified spending weights. Stopping is deferred by default when the
  cumulative probability target departs from the final target beyond the
  specified tolerance. Use `drift_action = "warn"` for sensitivity analysis,
  `replay_sequential_study()` to reproduce a simulation and
  `analyze_sequential_look()` to apply the rules to observed responses.

## Interpreting estimates and reporting results

* `check_influence()` measures how much an estimate changes when each
  participant or item is omitted. `check_robustness()` compares prespecified
  analyses of the same responses. Inspect changes, intervals and failed
  fits with `summary()`, `plot()` and `confint()`. For influence results,
  `coef()` and `vcov()` return the full-data conditional coefficients and
  their covariance.
* `summarize_influence()` is deprecated. Use `summary(result)` or, for a
  saved plain list, `summary(check_influence(saved_result))`.
* `summary()` and `plot()` on a calibrated model show diagnostics from
  `check_dgp()`. For fixed-word, pre/post and independent-study synthesis
  plans, `summary()` returns the performance table. Decision plots use
  shapes as well as colour to distinguish outcomes.

## Fixes

* A Laplace fit could fail when very few trials were incorrect. The fit
  now checks small changes in log likelihood more accurately without
  relaxing the convergence or curvature requirements.
* Converting a pilot fit no longer adds spurious slopes due to rounding.
  Design searches skip allocations that violate `max_run` and distinguish
  scenarios with different position or lapse effects.

# glmmplanr 0.1.1

* `plot()` now displays planned and null rates for fixed-word direct comparisons and independent-study synthesis plans. `plot_meta_designs()` compares saved synthesis candidates with event counts, eligible denominators and Monte Carlo intervals.
* `evaluate_fixed_word_design()` evaluates randomized comparisons on a prespecified word list. The plan retains arm-level failure reasons, marginal Post differences and SEs, counts under the planned and null effects, and a template for reporting the observed effect.

* GLMM planning reports show the counts behind detection, coverage and prespecified precision targets, including the number of attempts yielding a usable interval that covers the truth. Independent-study reports also count usable primary-study estimates across replications.

* `evaluate_prepost_meta_design()` compares specified sets of independent pre/post studies. Each replication fits the original binary-response GLMMs and separately pools their adjusted and pre-incorrect probability differences. Study fits, pooled intervals, heterogeneous nulls, coverage and precision attainment are available for inspection.
* `evaluate_prepost_design()` evaluates one binary pretest and one posttest on the same learner-item pairs in two arms. It reports separate sample-size performance and reporting templates for an all-pair standardized posttest difference and a difference among observed pre-incorrect pairs. Baseline and gain definitions can be recorded in the existing GLMM protocol fields.

* `specify_target(reporting = list(...))` records the outcome, scoring, time window, comparison and target populations. `synthesis_effect()$handoff` returns a study-effect row with separate fields for planning assumptions and observed estimates, sampling SEs and analysis details. Rasch recovery plans can document a cross-calibration link.
* `report_plan()` also reads independent-study meta-analysis results. It shows the allocations, heterogeneity scale, pooled decision rule, simulation denominators, and uncertainty about attainment. Declared shared items or overlapping cohorts require a corresponding dependence model.

* `synthesis_effect()` and `report_plan()` show each factor's numeric level codes alongside the cell weights defining the planned effect. They identify the coefficient or probability contrast and the sampling SE to report. The numeric coding matrices are available in `synthesis_effect(spec)$level_codes`.
* `evaluate_meta_design()` simulates independent studies with fresh participant and item samples, then evaluates detection, interval precision, and coverage of the pooled contrast under planned and null effects.

# glmmplanr 0.1.0

* Initial version.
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
