# glmmplanr 0.2.0

## Planning a study

* Compare specific participant and item counts with
  `optimize_sample_size(allocations = ...)`. Check the number of distinct
  items and repetitions per person with `summary()` before simulating.
* Print a target to check the comparison, its direction and units.
  For a saved result from `validate_design_point()`, read the overall
  decision first. A design can meet its power target while uncertainty
  about false positives still prevents a decision.
* Explore a range search with `plot(plan, type = "surface3d")`. The mesh
  shows predictions. Hover over a pair to check for simulation results.

## Moving from 0.1.3 or earlier

* Several functions now share an entry point. Choose the input source
  with `dgp_from(from = ...)`, the study type with `evaluate_design(type = ...)`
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
