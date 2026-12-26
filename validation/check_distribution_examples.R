# From the repository root with the candidate installed and plotly available:
# Rscript --vanilla validation/check_distribution_examples.R
# Exercise the real examples with small budgets. No performance claims use these runs.
library(glmmplanr)
stopifnot(requireNamespace("plotly", quietly = TRUE), !length(commandArgs(TRUE)))

check_examples <- function() {
  root <- getwd()
  out <- tempfile("distribution-")
  dir.create(out)
  setwd(out)
  on.exit(setwd(root))
  options(sass.cache = FALSE)

  optimize_sample_size <- function(spec, n_subj_range, n_item_range, nsim_final, control, ...) {
    glmmplanr::optimize_sample_size(spec, c(24, 28), c(16, 20), nsim_final = 2L, ...,
      control = plan_control(stage = "search", n_eval_init = 1L, n_eval_adapt = 1L,
        n_verify = 2L, nsim_init = 2L, nsim_topup = 2L, nsim_sensitivity = 2L))
  }
  validate_design_point <- function(spec, ..., nsim)
    glmmplanr::validate_design_point(spec, ..., nsim = 2L)
  plan_rasch <- function(..., nsim) glmmplanr::plan_rasch(..., nsim = 2L)

  source(file.path(root, "inst/examples/demo_latin_square_3afc.R"), local = TRUE)
  diff_pp <- vapply(scens, function(g) 100 * predict(g, weights = spec$contrast_weights), 0)
  stopifnot(isTRUE(all.equal(unname(diff_pp), c(5, 8, 10), tolerance = 1e-6)))

  source(file.path(root, "inst/gallery/build_gallery.R"), local = TRUE, encoding = "UTF-8")
  marginal <- function(p) {
    integrate(function(z) plogis(qlogis(p) + z * sqrt(1.05^2 + .80^2)) * dnorm(z),
              -Inf, Inf, rel.tol = 1e-10)$value
  }
  stopifnot(max(abs(naive_marg - vapply(c(.60, .72), marginal, 0))) < 1e-7,
            length(list.files("inst/gallery/figures", pattern = "[.]png$")) == 4L)
}
check_examples()

# Run the installed examples without the gallery's reduced simulation counts.
check_allocation <- function(topic, count, seed) {
  env <- new.env(parent = globalenv())
  if (is.null(topic)) {
    source(system.file("examples", "one-allocation.R", package = "glmmplanr",
                       mustWork = TRUE), local = env)
  } else {
    example(topic, character.only = TRUE, local = env, echo = FALSE, ask = FALSE)
  }
  x <- env$check
  settings <- attr(x, "validation_settings")
  stopifnot(identical(sort(x$condition), c("null", "planned")),
            all(x$nsim == count), settings$seed == seed,
            settings$n_subj == 48L, settings$n_item == 24L,
            identical(env$review, summary(x)),
            identical(env$study_report, report_plan(x, print_output = FALSE)))
  if (!is.null(topic)) stopifnot(env$review$decision == "hold")
  if (!is.null(env$schedule)) {
    stopifnot(env$schedule$trials_per_pair == 1L, env$schedule$n_trials_scheduled == 1152L)
  }
  message("Checked ", count, " simulations per condition at seed ", seed,
          " with decision ", env$review$decision)
  g <- settings$spec$dgp
  stopifnot(isTRUE(all.equal(unname(g$target_cell_probs), c(.60, .70))), g$chance == 1/3)
  list(g$target_cell_probs, g$Sigma_subj, g$Sigma_item, settings$limits)
}
invisible(check_allocation("glmmplanr", 16L, 1302L))
preview <- check_allocation("validate_design_point", 16L, 31072L)
full <- check_allocation(NULL, 500L, 31071L)
stopifnot(identical(preview, full))
