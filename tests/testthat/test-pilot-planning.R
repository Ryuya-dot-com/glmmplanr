test_that("published reference rows round-trip at their fitted intercept", {
  ref <- parameter_reference()
  expect_equal(nrow(ref), 5)
  expect_equal(ref$observed, ref$correct / ref$trials)
  expect_true(all(ref$subj_sd_se > 0 & ref$item_sd_se > 0))
  expect_equal(parameter_reference("3afc")$chance, 1/3)
  expect_equal(parameter_reference("lexical_decision")$items, c(404,404))
  expect_error(parameter_reference("3afc","nonword"), "format")
  for (j in seq_len(nrow(ref))) {
    x <- ref[j,]
    g <- calibrate_dgp(design_crossed(list()), x$cell_probs, chance = x$chance,
      subj_prob_range = x$subj_prob_range[[1]], item_prob_range = x$item_prob_range[[1]])
    expect_equal(unname(g$beta), x$intercept, tolerance=1e-7)
    expect_equal(unname(g$tau_item), x$item_sd)
    expect_equal(unname(g$tau_subj), x$subj_sd)
  }
})

test_that("pilot conversion preserves the fitted predictor and slope covariance across codings", {
  data <- transform(lme4::VerbAgg, y=r2=="Y")
  d <- design_crossed(list(situ=c("other","self")), "between_item")
  src <- list(data = "Verbal Aggression", score = "r2 == Y")
  h <- dgp_from_pilot(data, d, participant="id",item="item", source=src)
  expect_identical(h$source, src)
  expect_identical(h$pilot$n_trials, nrow(data))
  expect_equal(h$pilot$n_pairs, nrow(unique(data[c("id", "item")])))
  expect_match(parameter_description(h), "New pilot model")
  expect_match(h$pilot$formula, "situ", fixed = TRUE)
  expect_null(h$pilot$replacement)
  expect_equal(h$pilot$fitted_probs, h$target_cell_probs)
  expect_error(dgp_from_pilot(subset(data, situ == "self"), d, participant="id",item="item"),
               "every design cell")
  expect_equal(unname(h$tau_subj[1]), 1.3733, tolerance=.002)
  expect_equal(unname(h$tau_item[1]), .9978, tolerance=.002)
  expect_identical(unname(h$tau_subj[2]), 0)
  expect_identical(specify_target(h,"situ")$analysis_re, "intercept_only")
  m <- lme4::glmer(y ~ situ + (1+situ|id) + (1|item), data, family=binomial())
  g <- dgp_from_fit(m,d,"id","item")
  expect_match(parameter_description(g), "Supplied model")
  expect_match(g$pilot$formula, "situ", fixed = TRUE)
  X <- model.matrix(m)[match(d$cells$situ, data$situ),]
  expect_equal(unname(g$mu_cells), unname(drop(X %*% lme4::fixef(m))), tolerance=1e-8)
  A <- d$Z_subj_cells
  expect_equal(unname(A %*% g$Sigma_subj %*% t(A)),
               unname(X %*% lme4::VarCorr(m)$id %*% t(X)), tolerance=1e-8)
  # Reconstruct the same model using its coefficient table in treatment coding.
  td <- design_crossed(d$factors, "between_item", contrast = "treatment")
  V <- lme4::VarCorr(m)
  tab <- dgp_from_parameters(td, setNames(as.numeric(lme4::fixef(m)), colnames(td$X_cells)),
    unname(sqrt(diag(V$id))), sqrt(V$item[[1]]), corr_structure = list(subj = unname(cov2cor(V$id))))
  expect_equal(tab$mu_cells, g$mu_cells, tolerance = 1e-9)
  for (group in c("subj", "item")) {
    contribution <- function(x) {
      Z <- x$design[[paste0("Z_", group, "_cells")]]
      Z %*% x[[paste0("Sigma_", group)]] %*% t(Z)
    }
    expect_equal(contribution(tab), contribution(g), tolerance = 1e-9)
  }
  sd <- sqrt(diag(X %*% V$id %*% t(X)) + V$item[[1]])
  probs <- vapply(1:2, function(i) integrate(function(z)
    plogis(drop(X %*% lme4::fixef(m))[i] + sd[i] * z) * dnorm(z),
    -Inf, Inf, rel.tol = 1e-11)$value, 0)
  for (model in list(tab, g)) {
    expect_equal(unname(model$target_cell_probs), probs, tolerance=1e-8)
    expect_equal(specify_target(model, "situ", "pp")$true_effect_target,
                 100 * diff(probs), tolerance=1e-8)
  }
  changed <- dgp_from_fit(m,d,"id","item",cell_probs=c(.4,.5),source=src)
  expect_equal(changed$Sigma_subj,g$Sigma_subj)
  expect_equal(unname(changed$target_cell_probs),c(.4,.5))
  expect_equal(changed$pilot$fitted_probs, g$target_cell_probs, tolerance = 1e-8)
  scenario <- scenario_dgps(changed, "situ", effect_multiplier = c(half = .5))$half
  expect_identical(scenario$pilot, changed$pilot)
  expect_identical(scenario$source, src)
  v <- validate_design_point(specify_target(scenario, "situ", "logit"), 16, 8, nsim = 3L)
  txt <- report_plan(unserialize(serialize(v, NULL)), FALSE)
  for (field in c("Verbal Aggression", "316 participants, 24 items and 7584 trials",
                  "other = 0.4, self = 0.5", "multiplied by 0.5", "uncertainty was not propagated"))
    expect_match(txt, field, fixed = TRUE)
  expect_error(dgp_from_fit(m, d, "id", "item", source=list(data="")), "source")
  bad <- m
  bad@optinfo$conv$opt <- 1L
  expect_error(dgp_from_fit(bad, d, "id", "item"), "nonconverged")
  balanced <- transform(data, y = (as.integer(id) + as.integer(item)) %% 2)
  flat <- suppressMessages(lme4::glmer(y ~ situ + (1|id) + (1|item), balanced, family=binomial()))
  expect_true(lme4::isSingular(flat))
  expect_error(dgp_from_fit(flat, d, "id", "item"), "singular")
  expect_error(dgp_from_fit(m,d,"item","item"),"distinct")
  expect_error(dgp_from_fit(m,design_crossed(list()),"id","item"),"situ")
  expect_error(dgp_from_fit(list(),d),"binomial")
})

test_that("glmmTMB random columns respect grouping levels", {
  skip_if_not_installed("glmmTMB")
  data <- transform(lme4::VerbAgg,y=r2=="Y")
  m <- glmmTMB::glmmTMB(y ~ situ + (1+situ|id) + (1|item), data, family=binomial())
  d <- design_crossed(list(situ=c("other","self")), "between_item",contrast="treatment")
  g <- dgp_from_fit(m,d,"id","item")
  expect_equal(unname(g$beta),unname(glmmTMB::fixef(m)$cond),tolerance=1e-7)
  expect_equal(as.numeric(g$Sigma_subj),as.numeric(glmmTMB::VarCorr(m)$cond$id))
})

test_that("a guessing-adjusted pilot keeps its floor", {
  d <- design_crossed(list())
  g <- calibrate_dgp(d,.73,1/3,.8,.7)
  set.seed(1441)
  trials <- simulate_dgp_data(g,n_subj=80,n_item=36)
  p <- dgp_from_pilot(trials,d,chance=1/3)
  expect_equal(p$chance,1/3)
  expect_true(abs(p$target_cell_probs-.73)<.12)
})
