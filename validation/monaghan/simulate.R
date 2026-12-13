# Rscript --vanilla validation/monaghan/simulate.R 512 6
# Recreate design counts checked against the archived trial file by refit.R.
suppressPackageStartupMessages(library(lme4))
args <- as.integer(commandArgs(trailingOnly = TRUE))
stopifnot(length(args) == 2, all(args >= 1))
out <- "validation/monaghan"
d <- expand.grid(id = seq_len(80L), word = seq_len(16L), block = 1:3)
d$two <- as.numeric(d$word > 4)
d$local <- as.numeric(d$id > 40)
d$lang <- rep(c(1, 2, 1, 2), c(22, 18, 16, 24))[d$id]
d$n <- ifelse(d$two == 1, 4L, 8L)
stopifnot(sum(d$n) == 19200)
# Supplementary Table S2. Zero is the fitted standard logistic floor.
offset0 <- with(d, log(1.69) + block * log(1.55) + two * log(.63) +
                  local * log(1.21) + lang * log(1.16))
ctrl <- glmerControl(optimizer = "nloptwrap", optCtrl = list(maxfun = 50000), calc.derivs = FALSE)
fit <- function(y) {
  dat <- d
  dat$hit <- y
  full <- glmer(cbind(hit, n - hit) ~ block + two * local + lang +
                  (1 | id) + (1 | word), data = dat, family = binomial(), control = ctrl)
  reduced <- update(full, . ~ . - two:local, data = dat)
  lr <- 2 * as.numeric(logLik(full) - logLik(reduced))
  ok <- all(c(full@optinfo$conv$opt, reduced@optinfo$conv$opt) == 0) &&
    is.finite(lr) && lr >= -1e-5
  c(valid = ok, singular = isSingular(full) || isSingular(reduced),
    LR = lr, estimate = unname(fixef(full)["two:local"]))
}
# Common normal draws and binomial uniforms within each replicate.
sc <- data.frame(multiplier = c(0, .5, 1, 0, .5), slope_sd = c(0, 0, 0, .25, .25))
one <- function(i) {
  set.seed(130000L + i)
  shared <- offset0 + rnorm(80, sd = sqrt(.29))[d$id] + rnorm(16, sd = sqrt(.19))[d$word]
  varying <- rnorm(80)[d$id] * (d$two - .5) + rnorm(16)[d$word] * (d$local - .5)
  u <- runif(nrow(d))
  res <- lapply(seq_len(nrow(sc)), function(k) {
    eta <- shared + log(.62) * sc$multiplier[k] * d$two * d$local + sc$slope_sd[k] * varying
    y <- qbinom(u, d$n, plogis(eta))
    tryCatch(fit(y), error = function(e) {
      message("Replicate ", i, ", scenario ", k, ": ", conditionMessage(e))
      c(valid = 0, singular = NA, LR = NA, estimate = NA)
    })
  })
  data.frame(replicate = i, sc, do.call(rbind, res))
}
results <- parallel::mclapply(seq_len(args[1]), one, mc.cores = args[2], mc.set.seed = FALSE)
stopifnot(all(vapply(results, is.data.frame, logical(1))))
runs <- do.call(rbind, results)
runs$reject <- runs$valid == 1 & runs$LR > qchisq(.95, 1)
summary_rows <- do.call(rbind, lapply(seq_len(nrow(sc)), function(k) {
  r <- subset(runs, multiplier == sc$multiplier[k] & slope_sd == sc$slope_sd[k])
  n <- nrow(r)
  hit <- sum(r$reject)
  ci <- binom.test(hit, n)$conf.int
  data.frame(sc[k, ], simulations = n, valid = sum(r$valid), singular = sum(r$singular, na.rm = TRUE),
             rejected = hit, rate = hit/n, lower = ci[1], upper = ci[2])
}))
print(summary_rows)
write.csv(summary_rows, file.path(out, "simulation.csv"), row.names = FALSE)
write.csv(runs, file.path(out, "replicates.csv"), row.names = FALSE)
print(sessionInfo())
