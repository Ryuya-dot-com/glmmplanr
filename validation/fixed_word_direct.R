# From the source root with glmmplanr installed, run
# Rscript --vanilla validation/fixed_word_direct.R validation/fixed_word_direct.csv
library(glmmplanr)
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2)
verify_only <- length(args) == 2L
if (verify_only) stopifnot(identical(args[2L], "--verify"))

# Independent unequal-arm check. Reconstruct the first planned dataset using
# numerical integration per word, then fit the long responses with adaptive
# quadrature. Differentiate the uncompressed response-pattern likelihood.
bank <- c(w1 = 1, w2 = .2, w3 = -.4, w4 = -.9)
d <- data.frame(n_reference = 108L, n_comparison = 144L, words_a = 3L, words_b = 4L)
d$b_difficulty <- list(bank)
target <- c(.62, .67)
x <- evaluate_design(type = "fixed_words", d, target, nsim = 1, seed = 315)
offset <- vapply(target, function(p) {
  f <- function(a) mean(vapply(bank, function(b) {
    integrate(function(z) dnorm(z)*plogis(a + .8*z - b), -Inf, Inf, rel.tol = 1e-11)$value
  }, numeric(1))) - p
  uniroot(f, c(-10, 10), tol = 1e-12)$root
}, numeric(1))
set.seed(315, "Mersenne-Twister", "Inversion", "Rejection")
e0 <- rnorm(d$n_reference, sd = .8)
e1 <- rnorm(d$n_comparison, sd = .8)
u0 <- matrix(runif(length(e0)*length(bank)), nrow = length(e0))
u1 <- matrix(runif(length(e1)*length(bank)), nrow = length(e1))
obs <- function(u, e, a) (u < plogis(outer(e + a, bank, "-"))) * 1L
quad <- statmod::gauss.quad.prob(61, "normal")
independent_arm <- function(y) {
  n <- nrow(y)
  k <- ncol(y)
  dat <- data.frame(correct = as.vector(y), word = factor(rep(seq_len(k), each = n)),
                    learner = factor(rep(seq_len(n), k)))
  fit <- lme4::glmer(correct ~ 0 + word + (1|learner), data = dat, family = binomial(),
                     nAGQ = 15, control = lme4::glmerControl(optimizer = "bobyqa"))
  stopifnot(is.null(fit@optinfo$conv$lme4$messages), fit@optinfo$conv$opt == 0)
  par <- c(unname(lme4::fixef(fit)), log(unname(lme4::getME(fit, "theta"))))
  logits <- function(b) outer(quad$nodes * exp(b[k + 1L]), b[seq_len(k)], "+")
  nll <- function(b) {
    score <- outer(rowSums(y), quad$nodes * exp(b[k + 1L])) + drop(y %*% b[seq_len(k)])
    masses <- sweep(score, 2, rowSums(log1p(exp(logits(b)))) - log(quad$weights), "-")
    peak <- apply(masses, 1, max)
    -sum(peak + log(rowSums(exp(masses - peak))))
  }
  mean_fun <- function(b) sum(quad$weights * rowMeans(plogis(logits(b))))
  grad <- numDeriv::grad(mean_fun, par)
  list(mean = mean_fun(par), variance = drop(crossprod(grad, solve(numDeriv::hessian(nll, par), grad))))
}
ref <- independent_arm(obs(u0, e0, offset[1L]))
for (i in 1:2) {
  cmp <- independent_arm(obs(u1, e1, offset[c(2L, 1L)[i]]))
  alternative <- 100*c(cmp$mean - ref$mean, sqrt(cmp$variance + ref$variance))
  api <- unlist(x$replications[i, c("estimate_pp", "se_pp")], use.names = FALSE)
  stopifnot(all(abs(api - alternative) < .002))
  message(sprintf("%s: independent estimate/SE %.6f, %.6f pp; API %.6f, %.6f pp",
                  x$replications$condition[i], alternative[1L], alternative[2L], api[1L], api[2L]))
}

# Compare independent random draws against the enumerated two-word benchmark
# and against 4,096 earlier draws per layout from the shared-word experiment.
# The reference used the same normal learner SD, fixed quantiles and targets.
exact_arm_yield <- function(target) {
  # At n=5 only counts (2,1,1,1) and (1,1,1,2) for 00,01,10,11 are interior.
  difficulty <- .6*qnorm(c(.25, .75))
  integrate_normal <- function(f) integrate(function(z) f(z)*dnorm(z), -Inf, Inf,
                                             rel.tol = 1e-10)$value
  prob <- function(z, a, j) plogis(.8*z + a - difficulty[j])
  objective <- function(a) integrate_normal(function(z) (prob(z,a,1) + prob(z,a,2))/2) - target
  a <- uniroot(objective, c(-10, 10), tol = 1e-12)$root
  cells <- as.matrix(expand.grid(0:1, 0:1))
  mass <- apply(cells, 1, function(cell) integrate_normal(function(z) {
    dbinom(cell[1], 1, prob(z, a, 1)) * dbinom(cell[2], 1, prob(z, a, 2))
  }))
  60*prod(mass)*(mass[1] + mass[4])
}
exact <- exact_arm_yield(.62)*vapply(c(.67, .62), exact_arm_yield, numeric(1))
stopifnot(max(abs(exact - c(.00664787916502083, .00805444338334915))) < 1e-10)
layout <- data.frame(n_reference = c(4, 5, 24, 288), n_comparison = c(4, 5, 24, 288),
                     words_a = c(3, 3, 10, 10), words_b = c(2, 2, 10, 10))
reps <- c(32, 4096, 1024, 1024)
if (verify_only) {
  res <- read.csv(args[1L])
} else {
  rows <- lapply(seq_len(nrow(layout)), function(i) {
    s <- evaluate_design(type = "fixed_words", layout[i, ], nsim = reps[i], seed = 13500 + i)$summary
    cbind(layout[rep(i, nrow(s)), ], s)
  })
  res <- do.call(rbind, rows)
}
expected <- layout[rep(seq_len(nrow(layout)), each = 2L), ]
stopifnot(nrow(res) == 8L, all(res[names(layout)] == expected),
          identical(res$condition, rep(c("planned", "null"), 4L)),
          all(res$attempted == rep(reps, each = 2L)), all(res$detected <= res$valid),
          all(res$covered <= res$valid), all(res$valid <= res$attempted),
          all(abs(res$detection - res$detected / res$attempted) < 1e-12),
          all(abs(res$availability - res$valid / res$attempted) < 1e-12))
stopifnot(all(res$valid[1:2] == 0))
stopifnot(all(abs(res$availability[3:4] - exact) <
                5*sqrt(exact*(1-exact)/reps[2])))
reference <- c(563, 226, 3358, 186)/4096
stopifnot(all(abs(res$detection[5:8] - reference) <
                5*sqrt(reference*(1-reference)*(1/1024 + 1/4096))))
if (!verify_only) write.csv(res, args[1L], row.names = FALSE)
