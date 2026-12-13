# Re-score the earlier random-slope benchmark by p values. No refitting.
library(glmmplanr)
z <- readRDS("validation/reallocation_confirm.rds")
ref <- read.csv("validation/reallocation_confirm.csv")
score <- getFromNamespace("range_counts", "glmmplanr")
blocks <- lapply(z$blocks, function(b) {
  d <- b$draws
  a <- score(d, .05, .04, 5)
  e <- d$estimate[d$valid]
  se <- d$std_error[d$valid]
  diff <- 2 * pnorm(-abs(e / se)) < .05
  eq <- pmax(pnorm(-(e + 5) / se), pnorm((e - 5) / se)) < .04
  stopifnot(a$n_difference == sum(diff), a$n_equivalent == sum(eq),
            a$n_both == sum(diff & eq))
  stopifnot(abs(b$truth - b$arm$delta) < 1e-8)
  data.frame(delta = b$arm$delta, a)
})
total <- aggregate(. ~ delta, do.call(rbind, blocks), sum)
stopifnot(identical(total$delta, ref$delta), all(total$nsim == ref$n),
          all(total$n_valid == ref$n_valid), all(total$n_equivalent == ref$equivalent))
message(sum(total$nsim), " archived fits checked across ", nrow(total), " truths.")

# Independent reconstruction of every verification bound and choice from counts.
plans <- readRDS("validation/effect_range.rds")
plans$published <- readRDS("validation/monaghan/effect_range.rds")
stopifnot(max(abs(plans$published$settings$spec$contrast_weights - c(-1, 1, 0, 0))) < 1e-10)
for (p in plans) {
  a <- summary(p)
  s <- p$settings
  v <- p$verification
  print(p)
  print(a)
  stopifnot(all(v$nsim == 2048), all(p$screen$nsim == 128))
  dropped <- unique(p$screen$id[p$screen$status == "fail"])
  stopifnot(setequal(unique(v$id), setdiff(seq_len(nrow(a)), dropped)),
            all(table(v$id) == nrow(p$scenarios)))
  if (!nrow(v)) {
    stopifnot(is.null(p$optimal), all(a$status == "screened_out"))
    next
  }
  target <- v$role == "target"
  count <- ifelse(target, switch(s$goal, both = v$n_both,
    difference = v$n_difference, equivalence = v$n_equivalent),
    ifelse(v$truth_pp == 0, v$n_difference, v$n_equivalent) + v$nsim - v$n_valid)
  stopifnot(all(count == v$count))
  level <- 1 - .05 / (2 * nrow(v))
  ci <- function(k) as.numeric(binom.test(k, 2048, conf.level = level)$conf.int)
  b <- t(vapply(count, ci, numeric(2)))
  valid <- t(vapply(v$n_valid, ci, numeric(2)))
  stopifnot(max(abs(b - cbind(v$lo, v$hi))) < 1e-10,
            max(abs(valid - cbind(v$valid_lo, v$valid_hi))) < 1e-10)
  pass <- valid[, 1] >= .99 & ifelse(target, b[, 1] >= .80, b[, 2] <= .05)
  fail <- valid[, 2] < .99 | ifelse(target, b[, 2] < .80, b[, 1] > .05)
  stopifnot(all(v$status == ifelse(pass, "pass", ifelse(fail, "fail", "indeterminate"))))
  ok <- vapply(split(pass, v$id), all, logical(1))
  keep <- as.integer(names(ok)[ok])
  stopifnot(setequal(keep, which(a$status == "confirmed")))
  if (length(keep)) {
    x <- a[keep, ]
    winner <- with(x, order(n_subj * n_item, n_item, n_subj)[1])
    stopifnot(identical(p$optimal, x[winner, , drop = FALSE]))
  } else stopifnot(is.null(p$optimal))
}
message(sum(vapply(plans, function(p) sum(p$screen$nsim) + sum(p$verification$nsim),
                   numeric(1))), " new simulations checked.")
