# Reconstruct every selection and check exact fixed-budget equivalence.
# The independent 1,024-attempt reference classifications stay frozen.
source("validation/pilot_results.R")
args <- commandArgs(trailingOnly = TRUE)
folder <- if (length(args)) args[1] else "validation"
run <- readRDS(file.path(folder, "pilot_budget.rds"))
baseline <- readRDS("validation/pilot_sensitivity.rds")
required <- baseline$rules[c("fitted", "crossed")]
stopifnot(identical(run$budgets, c(64L, 256L, 1024L)),
  identical(run$inputs, tools::md5sum(names(run$inputs))),
  identical(dim(run$choices), c(2L, 3L, 288L)),
  identical(dimnames(run$choices)[1:2], list(names(required), as.character(run$budgets))),
  length(required$crossed) == 8L, identical(required$fitted, "base"))
old <- rbind(transform(study$fitted, key = "base"), transform(study$half, key = "half"),
             subset(baseline$extra, key %in% required$crossed))
old <- transform(old, budget = 64L, done = 64L, initial = 0L)
new <- run$checks
stopifnot(all(new$budget %in% run$budgets[-1]))
tab <- rbind(old[names(new)], new)
tab <- tab[order(tab$i, tab$design, tab$key, tab$budget), ]
stopifnot(!anyDuplicated(tab[c("i","design","key","budget")]),
  all(tab$design %in% ids), all(tab$key %in% required$crossed),
  all(pilots$status[tab$i] == "ok"), all(tab$done %% 64 == 0),
  all(tab$seed == 763000L + tab$i * 10L + match(tab$design, ids)))
# Verify count increments even when the smaller budget did not need this screen.
same <- duplicated(tab[c("i", "design", "key")])
previous <- function(a) ifelse(same, c(0, head(a, -1)), 0)
added <- tab$done - tab$initial
stopifnot(all(tab$initial == previous(tab$done)), all(added >= 0),
  all(tab$hits >= previous(tab$hits)), all(tab$valid >= previous(tab$valid)),
  all(tab$hits - previous(tab$hits) <= tab$valid - previous(tab$valid)),
  all(tab$valid - previous(tab$valid) <= added), all(tab$done <= tab$budget))

# Recompute Wilson lower bounds independently. Setting the unobserved tail
# to all failures or all valid hits must yield the same final decision.
for (n in run$budgets) {
  lower <- vapply(0:n, function(k) wilson(k,n)[1], 0)
  z <- tab[tab$budget == n, ]
  left <- n - z$done
  worst <- lower[1L + z$hits] >= .8 & z$valid >= .9 * n
  best <- lower[1L + z$hits + left] >= .8 & z$valid + left >= .9 * n
  stopifnot(identical(worst, best), identical(worst, z$pass))
  cells <- array(NA, dim = c(nrow(pilots), length(ids), length(required$crossed)),
                 dimnames = list(NULL, ids, required$crossed))
  cells[cbind(z$i, match(z$design, ids), match(z$key, required$crossed))] <- worst
  for (policy in names(required)) {
    # A skipped condition alone cannot reject a candidate.
    status <- apply(cells[,,required[[policy]],drop = FALSE], 1:2, all)
    selected <- run$choices[policy, as.character(n), ]
    stopifnot(all(is.na(selected) | selected %in% ids))
    if (n == 64L) stopifnot(identical(selected, baseline$choices[,policy]))
    for (i in seq_len(nrow(pilots))) {
      j <- match(selected[i], ids)
      if (pilots$status[i] != "ok") {
        stopifnot(is.na(j), all(is.na(status[i, ])))
      } else {
        before <- if (is.na(j)) length(ids) else j - 1L
        stopifnot(all(!status[i, seq_len(before)]))
        if (!is.na(j)) stopifnot(isTRUE(status[i, j]))
      }
    }
  }
}
# For each budget, compare the same original 96 pilots per group.
outcome <- function(choice) ifelse(is.na(choice), "none", reference$status[match(choice, ids)])
summaries <- differences <- transitions <- list()
for (group in unique(pilots$group)) for (policy in names(required)) {
  row <- pilots$group == group
  z <- pilots[row, ]
  info <- data.frame(people = z$n[1], items = z$m[1], rule = policy)
  choices <- run$choices[policy, , row]
  for (b in seq_along(run$budgets)) {
    z[[policy]] <- choices[b, ]
    counts <- summarize_policy(z, policy)
    stopifnot(counts$selected + counts$no_pass + counts$fit_excluded + counts$wrong_direction == nrow(z),
      counts$below + counts$unresolved + counts$meets_power == counts$selected)
    summaries[[length(summaries)+1L]] <- cbind(budget = run$budgets[b], counts)
    if (b == 1L) next
    for (a in seq_len(b-1L)) {
      left <- choices[a, ]
      right <- choices[b, ]
      x <- outcome(left)
      y <- outcome(right)
      cmp <- data.frame(info, from = run$budgets[a], to = run$budgets[b])
      levels <- c("pass", "fail", "indeterminate", "none")
      counts <- as.data.frame(table(before = factor(x, levels), after = factor(y, levels)),
                              responseName = "pilots")
      transitions[[length(transitions)+1L]] <- data.frame(cmp[rep(1L,nrow(counts)), ], counts)
      for (endpoint in c("selected","pass","fail","indeterminate")) {
        event <- function(v) if (endpoint == "selected") v != "none" else v == endpoint
        d <- as.integer(event(y)) - as.integer(event(x))
        differences[[length(differences)+1L]] <- data.frame(cmp, endpoint,
          pilots = length(d), gained = sum(d == 1L), lost = sum(d == -1L),
          difference_pp = 100 * mean(d), paired_mcse_pp = 100 * sd(d) / sqrt(length(d)),
          changed_allocation = sum(!is.na(left) & !is.na(right) & left != right))
      }
    }
  }
}
summary_table <- do.call(rbind, summaries)
paired <- do.call(rbind, differences)
transition <- do.call(rbind, transitions)
observed <- with(tab, paste(i, key, design))
reused <- sum(unique(observed[tab$budget == 64]) %in% observed[tab$budget > 64])
cost <- do.call(rbind, lapply(run$budgets[-1], function(n) {
  u <- tab$budget == n
  data.frame(budget = n, screens = sum(u), prefix_fits = sum(tab$initial[u]),
    additional_fits = sum(added[u]), invalid_new = sum((added - tab$valid + previous(tab$valid))[u]),
    short_screens = sum(u & tab$done < n), determined_tail = sum(n - tab$done[u]))
}))
stopifnot(nrow(summary_table) == 18L, nrow(paired) == 72L,
          sum(transition$pilots) == 288L * 2L * 3L)
for (b in 2:3) {
  cat("Fitted screen at 64 attempts and subsequent allocation at", run$budgets[b], "\n")
  print(table(screen, run$choices["fitted",b, ], useNA = "ifany"))
}
for (policy in names(required)) {
  print(table(before = run$choices[policy,1, ], after = run$choices[policy,3, ], useNA = "ifany"))
}
# The three independent pilot groups have equal weights in this comparison.
mix <- subset(paired, from == 64 & to == 1024)
mix$variance <- mix$paired_mcse_pp^2
totals <- aggregate(cbind(difference_pp, variance) ~ rule + endpoint, data = mix, FUN = sum)
print(transform(totals, difference_pp = difference_pp / 3,
                paired_mcse_pp = sqrt(variance) / 3, variance = NULL))
write.csv(summary_table, file.path(folder,"pilot_budget_summary.csv"), row.names = FALSE)
write.csv(paired, file.path(folder,"pilot_budget_paired.csv"), row.names = FALSE)
write.csv(transition, file.path(folder,"pilot_budget_transitions.csv"), row.names = FALSE)
write.csv(cost, file.path(folder,"pilot_budget_cost.csv"), row.names = FALSE)
print(summary_table[c("people","items","rule","budget","selected","below","meets_power",
                      "below_given_selection","responses_given_selection")], digits = 4)
print(cost)
cat("Reused 64-attempt screens", reused, "\n")
