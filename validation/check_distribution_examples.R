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
