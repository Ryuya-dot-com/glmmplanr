# glmmplanr 0.1.1

* `plot()` now displays planned and null rates for fixed-word direct comparisons and independent-study synthesis plans. `plot_meta_designs()` compares saved synthesis candidates with event counts, eligible denominators and Monte Carlo intervals.
* `evaluate_fixed_word_design()` evaluates randomized comparisons on a prespecified word list. The plan retains arm-level failure reasons, marginal Post differences and SEs, counts under the planned and null effects, and an observed-effect handoff.

* GLMM planning reports show the counts behind detection, coverage and prespecified precision targets, including the number of attempts yielding a usable interval that covers the truth. Independent-study reports also count usable primary-study estimates across replications.

* `evaluate_prepost_meta_design()` compares specified sets of independent pre/post studies. Each replication fits the original binary-response GLMMs and separately pools their adjusted and pre-incorrect probability differences. Study fits, pooled intervals, heterogeneous nulls, coverage and precision attainment are available for inspection.
* `evaluate_prepost_design()` evaluates one binary pretest and one posttest on the same learner-item pairs in two arms. It reports separate sample-size performance and observed-data handoffs for an all-pair standardized posttest difference and a difference among observed pre-incorrect pairs. Baseline and gain definitions can be recorded in the existing GLMM protocol fields.

* `specify_target(reporting = list(...))` records the outcome, scoring, time window, comparison and target populations. `synthesis_effect()$handoff` returns a study-effect row with separate fields for planning assumptions and observed estimates, sampling SEs and analysis details. Rasch recovery plans can document a cross-calibration link.
* `report_plan()` also reads independent-study meta-analysis results. It shows the allocations, heterogeneity scale, pooled decision rule, simulation denominators, and uncertainty about attainment. Declared shared items or overlapping cohorts require a corresponding dependence model.

* `synthesis_effect()` and `report_plan()` show each factor's numeric level codes alongside the cell weights defining the planned effect. They identify the coefficient or probability contrast and the sampling SE to report. The numeric coding matrices are available in `synthesis_effect(spec)$level_codes`.
* `evaluate_meta_design()` simulates independent studies with fresh participant and item samples, then evaluates detection, interval precision, and coverage of the pooled contrast under planned and null effects.

# glmmplanr 0.1.0

* Initial CRAN release.
* Declarative two-dimensional experimental and assessment design specifications
  for crossed participant-by-item (`design_crossed()`) and passage/testlet-nested
  (`design_testlet()`) binary response studies, including Latin-square,
  between-within, and incomplete-block (`items_per_subject`) schedules with
  separate trial-level attrition and participant dropout.
* Exact 1D Gauss-Hermite quadrature calibration (`calibrate_dgp()`,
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
