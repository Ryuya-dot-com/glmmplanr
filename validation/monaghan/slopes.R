# Exploratory sensitivity analysis, independent of the published model selection.
# Supply the original OSF data path as in refit.R.
suppressPackageStartupMessages(library(lme4))
path <- commandArgs(trailingOnly = TRUE)[1L]
stopifnot(unname(tools::md5sum(path)) == "c1edd88f220f15bb575c671edf7d4019")
dat <- subset(read.csv(path), block_number <= 3)
d <- aggregate(cbind(hits = accuracy, n = rep(1, nrow(dat))) ~
                 participant + Word + block_number + mapping_oneortwo +
                 local_global + bilingual_monolingual, dat, sum)
stopifnot(nrow(d) == 3840L, sum(d$n) == 19200L)
d$m <- as.numeric(d$mapping_oneortwo == "two") - .5
d$t <- as.numeric(d$local_global == "local") - .5
d$b <- d$block_number - 2
d$l <- d$bilingual_monolingual - 1.5
baseline <- cbind(hits, n - hits) ~ b + l + m * t + (1 | participant) + (1 | Word)
varying <- update(baseline, . ~ . + (0 + m | participant) + (0 + t | Word))
compare <- function(form, optimizer, rows = d) {
  opt <- if (optimizer == "bobyqa") list(maxfun = 1e5) else
    list(maxeval = 1e5, xtol_abs = 1e-8, ftol_abs = 1e-8)
  ctrl <- glmerControl(optimizer = optimizer, optCtrl = opt, calc.derivs = TRUE)
  full <- glmer(form, data = rows, family = binomial(), control = ctrl)
  reduced <- update(full, . ~ . - m:t, data = rows)
  check <- function(f) f@optinfo$conv$opt == 0 && is.null(f@optinfo$conv$lme4$messages)
  lr <- as.numeric(2 * (logLik(full) - logLik(reduced)))
  vc <- as.data.frame(VarCorr(full))
  print(vc)
  slope <- function(term) if (term %in% vc$var1) vc$sdcor[vc$var1 == term] else 0
  data.frame(optimizer, participant_mapping_sd = slope("m"), word_training_sd = slope("t"),
             log_or = fixef(full)[["m:t"]], se = sqrt(vcov(full)["m:t","m:t"]),
             LR = lr, p = pchisq(lr, 1, lower.tail = FALSE),
             converged = check(full) && check(reduced),
             singular = isSingular(full) || isSingular(reduced))
}
results <- rbind(compare(baseline, "nloptwrap"), compare(varying, "nloptwrap"),
                 compare(varying, "bobyqa"))
print(results)
stopifnot(abs(results$LR[1] - 39.611) < .005)
write.csv(results, "validation/monaghan/slopes.csv", row.names = FALSE)

# Verify the grouped likelihood-ratio comparisons with all 19,200 individual responses.
raw <- transform(dat, b = block_number - 2, l = bilingual_monolingual - 1.5,
                 m = as.numeric(mapping_oneortwo == "two") - .5,
                 t = as.numeric(local_global == "local") - .5)
trial_check <- rbind(compare(update(baseline, accuracy ~ .), "bobyqa", raw),
                     compare(update(varying, accuracy ~ .), "bobyqa", raw))
print(trial_check)
stopifnot(max(abs(trial_check$LR - results$LR[c(1, 3)])) < .005,
          max(abs(trial_check$log_or - results$log_or[c(1, 3)])) < .001)
write.csv(trial_check, "validation/monaghan/individual_trials.csv", row.names = FALSE)
