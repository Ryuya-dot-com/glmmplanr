#' @details
#' A data-generating process (DGP) describes the responses you expect to
#' observe. To plan participant and item counts, start with [design_crossed()]. Supply expected response probabilities with
#' [calibrate_dgp()], published coefficients with `dgp_from(from = "parameters")`,
#' or pilot responses with `dgp_from(from = "pilot")`. Inspect the resulting
#' probabilities with [check_dgp()].
#'
#' Define the effect and success criterion with [specify_target()].
#' Compare allocations with [optimize_sample_size()] and check the selected
#' design with fresh simulations using [validate_design_point()]. For a
#' range of plausible effects, see the experimental [plan_effect_range()].
#'
#' For Rasch calibration of a known list of items, use `plan_rasch(bank = "fixed")`.
#' For new samples of both people and items, use `plan_rasch(bank = "sampled")`.
#'
#' See `vignette("planning-workflows", package = "glmmplanr")` for worked
#' examples and `vignette("validation-and-scope", package = "glmmplanr")`
#' for the evidence behind each method.
#' @keywords package
#' @useDynLib glmmplanr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom rlang .data
"_PACKAGE"

utils::globalVariables("p")
