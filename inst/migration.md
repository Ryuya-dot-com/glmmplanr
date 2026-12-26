# Moving a planning script to glmmplanr 0.2.0

## Earlier builds labelled 0.2.0

Record the source commit or archive checksum with the seed. Recreate
unsigned schedules, resolve duplicate coefficient names by renaming
factors, and specify each between-unit factor once. Repeat affected
marginal and fixed-word interval calculations. Refit correlated or
guessing models if the original build used conditional covariance.
Rerun single-scenario Gaussian process searches with Bonferroni adjustment
before adding simulations. Saved decisions used a different comparison
count. Keep historical results associated with the build that made them.

## Versions up to 0.1.3

Keep the original package, scripts, random seeds and results together when
reproducing a previous analysis. For a new plan based on 0.1.3 or earlier,
check two assumptions before changing function calls.

* **Slope variation.** A single `slope_sd_ratio = 0.30` with participant and
  item intercept SDs of 0.8 and 0.6 now gives slope SDs of 0.24 and 0.18
  logits. Earlier versions used 0.30 for both. For a two-condition model,
  `subj_sd = c(0.8, 0.30)` and `item_sd = c(0.6, 0.30)` preserve those earlier
  SDs. If you intended the ratio, recalibrate, repeat the search and run a
  new independent check. Saved results retain their original assumptions.
* **Random streams.** The search, null check and planned-effect check use
  separate streams. Reusing an earlier seed can give different simulation
  counts. If a check helped select the design, verify it again with a fresh
  seed. Record the version, inputs, seeds and decision limits.

## Which participants and which words?

The example has two available allocations. Each learner sees eight words.
A pair of endpoints in each of the two range arguments would define a grid
of 65 combinations. Use one row per available allocation to keep the two
choices separate. The rows below require 384 and 576 scheduled responses.
After dropout and trial loss the rounded expectations are 328 and 492.

```r
library(glmmplanr)
d <- design_crossed(list(method = c("restudy", "retrieval")),
                    items_per_subject = 8, attrition = .10, participant_dropout = .05)
pairs <- data.frame(n_subj = c(48, 72), n_item = c(16, 24))
summary(d, allocations = pairs)
schedule <- generate_design_schedule(d, 48, 16)
print(schedule)
summary(schedule)
g <- calibrate_dgp(d, c(restudy = .60, retrieval = .70),
                   subj_sd = c(.8, .3), item_sd = c(.6, .2))
predict(g)
sp <- specify_target(g, "method", scale = "pp", minimum = c(precision = .95),
                     ci_width = 10, prob_se_method = "joint_delta")
print(sp)
```

The allocation table gives counts before generating a schedule. For a
run-length limit, check the actual schedule before using an allocation.
An item set ignores order and condition. Even with identical trial counts,
different learners can see different sets of items. Recreate older plain
list schedules from their original design and seeds to use the new methods.

This precision goal requires the **full** interval width to be at most 10
percentage points in at least 95% of simulations. The interval level is
controlled separately by `alpha`. Omit `power_min` for width alone.
With `minimum`, omit `criterion`, `power_min` and any explicit
`plan_control(stage = "target", ci_assurance = ...)`. Use `c(detection = .8, precision = .95)`
to assess separate rates or `c(joint = .8)` to count success on both in the
same simulated study. For detection alone omit `ci_width`.

```r
# A small demonstration. These counts cannot establish an adequate sample size.
fit <- optimize_sample_size(sp, allocations = pairs, nsim_final = 4, seed = 415,
                            verbose = FALSE, control = plan_control(stage = "search", nsim_sensitivity = 0))
plot(fit)
as.data.frame(fit)[c("n_subj", "n_item", "aipe_prob", "decision_status")]
# Check an illustration candidate independently with a different seed.
checked <- validate_design_point(sp, 48, 16, nsim = 4, seed = 1301,
  limits = c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075))
print(checked)
summary(checked)
```

For exact pairs `plot(fit)` shows verified rates and simulation uncertainty.
The points represent evaluated candidates only. `print(checked)` gives the
overall decision first. A target can pass while a false-positive bound
remains unresolved. For saved objects, load the package before printing.
Use `summary(checked)$decision` for code and `as.data.frame(checked)` for
selected columns. Use `print(checked, details = TRUE)` for the original
rows. Justify the limits for your application and choose a simulation
budget that can resolve them.

## Which comparison does the study ask about?

A delayed-only contrast and an average over occasions can differ. The
illustration uses independent assigned trials for the four conditions.
It does not model the same word tested twice in each learner.

```r
timed <- design_crossed(list(method = c("restudy", "retrieval"),
                             time = c("immediate", "delayed")))
cells <- c(restudy_immediate = .50, restudy_delayed = .60,
           retrieval_immediate = .75, retrieval_delayed = .65)
late <- c(restudy_immediate = 0, restudy_delayed = -1,
          retrieval_immediate = 0, retrieval_delayed = 1)
delayed_target <- function(probs) {
  model <- calibrate_dgp(timed, probs, subj_sd = .6, item_sd = .4)
  specify_target(model, "method", scale = "pp", minimum = c(detection = .80),
                 control = plan_control(stage = "target", contrast_weights = late),
                 prob_se_method = "joint_delta")
}
s5 <- delayed_target(cells)
s3 <- delayed_target(replace(cells, "retrieval_delayed", .63))
stopifnot(abs(s5$true_effect_target - 5) < 1e-6,
          abs(s3$true_effect_target - 3) < 1e-6)
print(s3)
```

Here only retrieval at the delayed occasion was changed. Other assumptions
are possible. To evaluate those targets, pass each specification to
`validate_design_point()` with the intended allocation and a fresh seed.
When varying a marginal effect across more than two cells, supply named
weights to `scenario_dgps()` and `plan_effect_range()`. They must identify
one model contrast. These functions reject the custom delayed weights
above because varying just the main effect would change the question.
A coefficient multiplier changes a conditional logit coefficient.

```r
cases <- data.frame(scenario = c("small", "large"), difference_pp = c(5, 10),
                    slope_multiplier = c(.5, 2))
scenarios <- scenario_dgps(g, "method", cases = cases)
fixed <- scenario_dgps(g, cases = cases[c("scenario", "slope_multiplier")])
```

The second call preserves the marginal probabilities while changing the
slope SDs. To reproduce the earlier default sensitivity scenarios, use
`data.frame(scenario = c("optimistic", "standard", "conservative"), slope_multiplier = c(.70, 1, 1.35))`.

## Choosing the scope explicitly

Name the argument that chooses the analysis. For example,
`plan_rasch(bank = "fixed", ...)` and `plan_rasch(bank = "sampled", ...)`
ask different questions. The estimation method within a fixed bank does
not change the population to which the results apply. Use named inputs
for the selected mode. See the mode links in each help page for defaults.

| Earlier entry | Replacement in 0.2.0 |
|---|---|
| `calibrate_control()`, `target_control()`, `optimize_control()` | `plan_control(stage = "calibration", ...)`, `"target"` or `"search"` |
| `dgp_from_parameters()`, `dgp_from_pilot()`, `dgp_from_fit()` | Keep these calls for argument completion. The corresponding `dgp_from()` modes are `"parameters"`, `"pilot"` and `"fit"`. |
| `study_reference()`, `parameter_reference()` | `reference_data(kind = "study", ...)` or `"task"` |
| `evaluate_fixed_word_design()`, `evaluate_prepost_design()` | `evaluate_design(type = "fixed_words", ...)` or `"prepost"` |
| `evaluate_meta_design()`, `evaluate_prepost_meta_design()`, `evaluate_sequential_design()` | `evaluate_design(type = "meta", ...)`, `"prepost_meta"` or `"sequential"` |
| `plan_rasch_fixed_bank()`, `plan_rasch_precision()` | `plan_rasch(bank = "fixed", ...)` or `"sampled"` |
| `mafc_qlogis()`, `mafc_plogis()`, `prob_range_to_sd()`, `sd_to_prob_range()` | `convert_scale(to = "logit", ...)`, `"probability"`, `"sd"` or `"range"` |
| `true_prob_effect(g, w)` | `predict(g, weights = w)` with **named** weights, on the probability scale. Use `type = "conditional"` for zero random effects. A trial process requires a schedule. |
| `switch_preference()`, `topup_verification()` | `update(plan, action = "rerank", prefer = "fewer_items")` or `update(plan, action = "topup", nsim_extra = 100)` |
| `screen_effect_range()`, `verify_effect_range()` | `update(preview, action = "screen")` or `update(screened, action = "verify")` |

Reranking reuses saved results. Adding replications and progressing from
a preview to a screen or from a screen to verification can run simulations.
Keep a copy of the original result. Name every argument after the plan.
For example, replace `switch_preference(plan, "fewer_items")` with
`update(plan, action = "rerank", prefer = "fewer_items")`. When adding
replications, specify `nsim_extra`. Set `workers = 1L` for sequential
execution or omit it to reuse the worker count from the search.

```r
ref <- reference_data(kind = "study", id = "monaghan_2026")
published <- dgp_from(from = "parameters", design = ref)
w <- cell_contrast_weights(published$design, ref$effect)
100 * predict(published, weights = w)
sizes <- data.frame(n_reference = 12, n_comparison = 12, words_a = 4, words_b = 4)
summary(evaluate_design(type = "fixed_words", designs = sizes, nsim = 2))
bank <- plan_rasch(bank = "fixed", item_difficulties = seq(-1, 1, length.out = 6),
                   n_subj = 24, max_error = c(difficulty = .8), nsim = 2)
summary(bank)
```

## Which calls have changed?

| Earlier call | Replacement |
|---|---|
| `design_testlet(factors, 6)` | `design_crossed(factors, allocation = "testlet", testlet_size = 6)` |
| `compute_scheduled_trials(d, n, k)` | `summary(d, allocations = pairs)$scheduled` for a table with columns `n_subj` and `n_item` |
| `compute_expected_trials(d, n, k)` | `summary(d, allocations = pairs)$expected_rounded` |
| `sensitivity_dgps(g, slopes)` | `scenario_dgps(g, cases = data.frame(scenario = names(slopes), slope_multiplier = unname(slopes)))` for named slopes |
| `simulate_dgp_data(g, schedule)` | `simulate(g, schedule = schedule)[[1]]`. The list always has one data frame per study. |
| `leave_one_out_influence(sp, trials)` | `check_influence(sp, trials)`. Use `unclass()` only when an older script requires a plain list. |
| `summarize_influence(saved)` | `summary(check_influence(saved))` for an earlier plain list, or `summary(x)` for a current result |
| `plot_meta_designs(list(A = first, B = second))` | `plot(first, label = "A", compare = list(B = second))` with a classed first plan. An earlier plain list can be an additional plan. |

Use `predict(g)` for marginal probabilities and `predict(g, type = "conditional")`
at zero random effects. `predict(g, type = "link")` gives the linear predictor.
Only existing reference cells are supported. For schedule-dependent
effects use `predict(g, weights = w, schedule = schedule)` with the schedule. For observed data,
`vcov(x)` on a `check_influence()` result describes the full-data fixed
coefficients. `confint(x, type = "target")` uses the target scale and
the stored approximation. Neither is a Monte Carlo interval for a
planning rate. A simulation plan supplies no likelihood for `anova()`.
