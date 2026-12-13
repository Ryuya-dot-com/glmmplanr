# Recount the archived fits in base R. No GLMM package or fitting needed.
args <- commandArgs(trailingOnly = TRUE)
directory <- if (length(args)) args[1] else "validation"
study <- readRDS(file.path(directory, "pilot_situations.rds"))
x <- study$fits
n <- study$n
stopifnot(study$seed == 775301L, n == 2048L, nrow(x) == 32L * n,
  identical(study$limits, c(min_valid_rate = .90, min_coverage = .925, max_null_detection = .075)),
  identical(study$probabilities$planned, c(other = .55, self = .45)),
  abs(diff(study$probabilities$null)) < 1e-9,
  !anyNA(x$valid), all(x$status[x$valid] == "converged"),
  all(is.finite(x$estimate[x$valid])), all(is.finite(x$se[x$valid]) & x$se[x$valid] > 0))
x <- x[order(x$condition, x$replication), ]
half <- qnorm(.975) * x$se
x$detect <- x$valid & abs(x$estimate) > half
x$narrow <- x$valid & 2 * half <= 15
x$joint <- x$detect & x$narrow
x$coverage <- ifelse(x$valid, abs(x$estimate - ifelse(x$condition == "null", 0, -10)) <= half, NA)
grid <- expand.grid(analysis = c("omit", "include"), situations = c(4L,20L,40L,60L),
                    share = c(0,.25), stringsAsFactors = FALSE)
cases <- lapply(seq_len(nrow(grid)), function(i) {
  a <- grid[i, ]
  z <- x[x$analysis == a$analysis & x$situations == a$situations & x$share == a$share, ]
  stopifnot(identical(z$condition, rep(c("null","planned"), each = n)),
    identical(z$replication, rep(seq_len(n), 2L)))
  list(null = z[z$condition == "null", ], planned = z[z$condition == "planned", ])
})
# The four no-situation generators are one common dataset per replication.
for (i in which(grid$analysis == "include")) {
  for (arm in c("null", "planned")) {
    a <- cases[[i]][[arm]]
    b <- cases[[i-1L]][[arm]]
    stopifnot(identical(a$response, b$response), identical(a$other, b$other),
      identical(a$self, b$self), !anyDuplicated(a$response))
    if (grid$share[i] == 0) {
      original <- cases[[1]][[arm]]
      stopifnot(identical(b$response, original$response), identical(b$estimate, original$estimate),
        identical(b$se, original$se), identical(b$valid, original$valid))
    }
  }
}
stopifnot(length(unique(x$response)) == 2L * n * 5L)

rate <- function(event, name) {
  k <- sum(event, na.rm = TRUE)
  m <- sum(!is.na(event))
  ci <- if (m) as.numeric(suppressWarnings(prop.test(k, m, correct = FALSE))$conf.int) else c(NA, NA)
  setNames(c(k, if (m) k/m else NA_real_, ci), paste0(name, c("_count", "", "_lo", "_hi")))
}

summarize <- function(case) {
  p <- case$planned
  h <- case$null
  ok <- p$valid
  r <- c(rate(h$detect, "false_positive"), rate(p$detect, "power"), rate(p$narrow, "precision"),
         rate(p$joint, "joint"), rate(p$coverage, "coverage"))
  pass <- c(valid = min(sum(ok), sum(h$valid)) >= .9 * n, null = r[["false_positive_hi"]] <= .075,
            coverage = r[["coverage_lo"]] >= .925, joint = r[["joint_lo"]] >= .80)
  fail <- c(valid = !pass[["valid"]], null = r[["false_positive_lo"]] > .075,
            coverage = r[["coverage_hi"]] < .925, joint = r[["joint_hi"]] < .80)
  data.frame(attempts_per_arm = n, null_valid = sum(h$valid), planned_valid = sum(ok),
    planned_other = mean(p$other) / 4800, planned_self = mean(p$self) / 4800,
    null_other = mean(h$other) / 4800, null_self = mean(h$self) / 4800,
    bias_pp = mean(p$estimate[ok]) + 10, width_pp = 2 * qnorm(.975) * mean(p$se[ok]),
    as.data.frame.list(r),
    decision = if (any(fail, na.rm = TRUE)) "revise" else if (isTRUE(all(pass))) "meets_limits" else "hold",
    failed = paste(names(fail)[which(fail)], collapse = "+"),
    unresolved = paste(names(pass)[which(is.na(pass) | (!pass & !fail))], collapse = "+"))
}
summary_table <- cbind(grid, items_per_situation = 120L / grid$situations,
                       do.call(rbind, lapply(cases, summarize)))

# Matched differences. Only coverage requires two usable intervals.
compare <- function(i, j, change) {
  a <- cases[[i]]
  b <- cases[[j]]
  compare_event <- function(u, v, event) {
    keep <- !is.na(u) & !is.na(v)
    d <- as.integer(u[keep]) - as.integer(v[keep])
    data.frame(change, share = grid$share[i], situations = grid$situations[i],
      analysis = grid$analysis[i], reference_share = grid$share[j],
      reference_situations = grid$situations[j], reference_analysis = grid$analysis[j],
      event, pairs = length(d), first_only = sum(d == 1), reference_only = sum(d == -1),
      difference_pp = 100 * mean(d), mcse_pp = 100 * sd(d) / sqrt(length(d)))
  }
  rbind(compare_event(a$null$detect, b$null$detect, "false_positive"),
        compare_event(a$planned$detect, b$planned$detect, "power"),
        compare_event(a$planned$narrow, b$planned$narrow, "precision"),
        compare_event(a$planned$joint, b$planned$joint, "joint"),
        compare_event(a$planned$coverage, b$planned$coverage, "coverage"))
}
paired <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  a <- grid[i, ]
  ref <- which(grid$analysis == a$analysis & grid$share == a$share & grid$situations == 20L)
  rbind(if (a$analysis == "include") compare(i, i-1L, "analysis"),
        if (a$situations != 20L) compare(i, ref, "layout"),
        if (a$share > 0) compare(i, which(grid$analysis == a$analysis &
          grid$situations == a$situations & grid$share == 0), "variance"))
}))
stopifnot(nrow(paired) == 140L,
  all(abs(with(paired, (first_only - reference_only) * 100 / pairs - difference_pp)) < 1e-10,
      na.rm = TRUE))
write.csv(summary_table, file.path(directory, "pilot_situation_summary.csv"), row.names = FALSE)
write.csv(paired, file.path(directory, "pilot_situation_paired.csv"), row.names = FALSE)
print(summary_table[c("share","situations","analysis","false_positive","power","coverage","joint","decision")],
      digits = 4)
if (any(!x$valid)) print(table(x$reason[!x$valid]))
