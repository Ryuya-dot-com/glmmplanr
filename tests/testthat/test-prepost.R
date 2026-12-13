test_that("calibrated transition probabilities condition on the observed pretest", {
  s <- list(subj_sd = .8, item_sd = .6, pre_prob = .35, pre_post_cor = .65,
    post = matrix(c(.25, .80, .40, .84), 2L))
  b <- prepost_offsets(s)
  # Independent numerical integration, conditioning first on the PRE intercept.
  norm_mean <- function(fn) stats::integrate(function(z) stats::dnorm(z) * fn(z),
    -9, 9, rel.tol = 1e-9)$value
  p_pre <- function(z) stats::plogis(b$pre + z)
  expect_equal(norm_mean(p_pre), s$pre_prob, tolerance = 1e-8)
  for (a in 1:2) for (i in 1:2) {
    joint <- norm_mean(function(z) {
      pr <- if (i == 2L) p_pre(z) else 1 - p_pre(z)
      post <- vapply(z, function(u) norm_mean(function(v) {
        stats::plogis(b$post[i, a] + s$pre_post_cor*u + sqrt(1 - s$pre_post_cor^2)*v)
      }), numeric(1))
      pr * post
    })
    expect_equal(joint / c(1 - s$pre_prob, s$pre_prob)[i], s$post[i,a], tolerance = 1e-7)
  }
})

test_that("pre/post reports keep the two estimands, denominators and observed fields distinct", {
  set.seed(104)
  rng <- .Random.seed
  x <- evaluate_prepost_design(18, 12, .4, c(treatment=.42, control=.30), c(.8,.82),
    reference_pre = .6, pre_post_cor = .6, nsim=3, reporting=list(effect_id="vocab", timepoint="day 7"))
  expect_identical(.Random.seed, rng)
  expect_equal(x$summary$truth_pp, c(6,12))
  expect_equal(x$handoff$assumed_value, x$summary$truth_pp)
  expect_identical(x$handoff$effect_id, c("vocab/adjusted", "vocab/pre0"))
  expect_equal(x$handoff$reference_pre_correct, c(.6,0))
  expect_true(all(is.na(x$handoff$yi) & is.na(x$handoff$sei)))
  expect_match(report_plan(unserialize(serialize(x, NULL)), FALSE), "day 7")
  low <- x
  low$summary$coverage_hi[2] <- .93
  expect_match(report_plan(low, FALSE), "upper Monte Carlo bound for pre0")
  expect_equal(x$replications$n_pairs[x$replications$analysis=="adjusted"], rep(432,3))
  expect_true(all(x$replications$n_pairs[x$replications$analysis=="pre0"] < 432))
  expect_equal(x$summary$detection, x$summary$detected / 3)
  expect_equal(x$summary$coverage, x$summary$covered / x$summary$valid)
  empty <- evaluate_prepost_design(2,2,.999, c(.1,.2),c(.8,.9),
    reference_pre=1, subj_sd=0, item_sd=0, nsim=1)
  txt <- report_plan(empty, FALSE)
  expect_match(txt, "Coverage not estimable (0 eligible replications)", fixed = TRUE)
  expect_match(txt, "Zero exclusion 0.0% (0/1)", fixed = TRUE)
  expect_equal(empty$replications$n_pairs, c(8,0))
  expect_equal(empty$summary$detection, c(0,0))
  expect_true(all(is.na(empty$summary$coverage)))
  expect_error(evaluate_prepost_design(8,4,.5,c(a=.1,b=.2),c(.8,.9)), "Name")
  expect_error(evaluate_prepost_design(8,4,.5,c(.1,.2),c(.8,.9),pre_post_cor=2), "cor")
})

test_that("both estimands agree with an independently fitted crossed logistic model", {
  # Fixed seed and independent population calibration for the zero-correlation case.
  n <- 100L
  m <- 32L
  z_mean <- function(mu, sd) stats::integrate(function(z)
    stats::plogis(mu + sd*z)*stats::dnorm(z), -9, 9)$value
  offset <- function(p) stats::uniroot(function(mu) z_mean(mu, sqrt(.52)) - p, c(-10,10), tol=1e-10)$root
  cells <- vapply(c(.30,.8,.42,.82), offset, numeric(1))
  obs <- with_rng_stream(781L, {
    subject <- rep(seq_len(n), each=m)
    item <- rep(seq_len(m), n)
    arm <- as.integer(subject > n/2)
    re <- function() .6*rnorm(n)[subject] + .4*rnorm(m)[item]
    u <- re()
    pre <- rbinom(n*m, 1L, plogis(offset(.4) + u))
    v <- re()
    y <- rbinom(n*m, 1L, plogis(cells[1L + pre + 2L*arm] + v))
    data.frame(subject, item, arm, pre, y)
  })
  x <- evaluate_prepost_design(n/2, m, .40, c(.30,.42), c(.80,.82), nsim=1, seed=781)
  expect_equal(x$replications$n_pairs, c(n*m, sum(obs$pre == 0)))
  for (id in c("adjusted", "pre0")) {
    all <- id == "adjusted"
    fit <- if (all) lme4::glmer(y ~ arm*pre + (1|subject) + (1|item), data=obs, family=binomial()) else
      lme4::glmer(y ~ arm + (1|subject) + (1|item), data=obs[obs$pre == 0, ], family=binomial())
    re_sd <- sqrt(sum(vapply(lme4::VarCorr(fit), as.numeric, numeric(1))))
    grid <- data.frame(arm=c(0,0,1,1),pre=c(0,1,0,1))
    X <- model.matrix(if (all) ~arm*pre else ~arm, grid)
    p <- vapply(drop(X %*% lme4::fixef(fit)), z_mean, numeric(1), sd=re_sd)
    # Allow the native regularized fit and independent unpenalized fit to differ.
    target <- 100 * sum(c(-.6,-.4,.6,.4)*p)
    expect_lt(abs(x$replications$estimate_pp[x$replications$analysis == id] - target), 1)
  }
})

test_that("gain definitions and denominator policies travel with standard planning reports", {
  d <- design_crossed(list(time=c("pre", "post")), allocation="crossed")
  g <- calibrate_dgp(d, c(.4,.6), subj_sd=.6, item_sd=.4)
  s <- specify_target(g, "time", scale="pp", reporting=list(
    baseline_unit="learner-item response", gain_numerator="post minus pre",
    gain_denominator="maximum possible minus pre, per learner; pre-ceiling undefined"))
  e <- synthesis_effect(s)
  expect_equal(e$assumed_value, 20, tolerance=1e-7)
  expect_match(e$text, "A nonlinear relative gain requires a separate estimate")
  expect_identical(e$handoff$gain_denominator, s$reporting$gain_denominator)
})
