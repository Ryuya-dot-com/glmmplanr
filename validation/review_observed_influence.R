# Summarize the completed case-deletion study and cross-check selected datasets with glmer.
library(glmmplanr)
library(ggplot2)
args <- commandArgs(TRUE)
out <- if (length(args)) args[1L] else "validation/observed_influence"
rows <- read.csv(file.path(out, "replications.csv.gz"))
cases <- read.csv(file.path(out, "scenarios.csv"))
metrics <- read.csv(file.path(out, "summary.csv"))
full <- rows[rows$unit == "participant", ]
key <- c("id", "rep_id")
paired <- merge(subset(full, engine == "bayes_laplace"), subset(full, engine == "cpp_laplace"),
                by = key, suffixes = c("_reg", "_ml"))
stopifnot(nrow(full) == 2L * nrow(paired), !anyDuplicated(paired[key]))
engine_pairs <- do.call(rbind, lapply(split(paired, paired$id), function(a) {
  reg <- is.finite(a$lower_reg)
  ml <- is.finite(a$lower_ml)
  truth <- with(cases[cases$id == a$id[1L], ], if (altered == "none") 100 * (p1-p0) else NA_real_)
  cr <- a$lower_reg <= truth & a$upper_reg >= truth
  cm <- a$lower_ml <= truth & a$upper_ml >= truth
  common <- reg & ml
  data.frame(id = a$id[1], attempted = nrow(a), both = sum(common),
    only_regularized = sum(reg & !ml), only_unpenalized = sum(ml & !reg),
    neither = sum(!reg & !ml), regularized_covered_on_both = sum(cr[common]),
    unpenalized_covered_on_both = sum(cm[common]),
    median_absolute_difference_pp = median(abs(a$estimate_reg[common] - a$estimate_ml[common])))
}))
write.csv(engine_pairs, file.path(out, "paired_engines.csv"), row.names = FALSE)

alterations <- subset(rows, (id == "altered_person" & unit == "participant") |
                            (id == "altered_item" & unit == "item"))
matched <- merge(alterations, subset(rows, id == "balanced"), by = c("rep_id", "unit", "engine"),
                 suffixes = c("_altered", "_clean"))
stopifnot(nrow(matched) == nrow(alterations), all(matched$nominated_id_altered == matched$nominated_id_clean),
  isTRUE(all.equal(matched$nominated_estimate_altered, matched$nominated_estimate_clean, tolerance = 1e-10)))
altered_pairs <- do.call(rbind, lapply(split(matched, list(matched$unit, matched$engine)), function(a) {
  ok <- is.finite(a$nominated_change_clean) & is.finite(a$nominated_change_altered)
  ct <- a$nominated_top_clean[ok]
  at <- a$nominated_top_altered[ok]
  data.frame(engine = a$engine[1], unit = a$unit[1], attempted = nrow(a), comparable = sum(ok),
    median_changed_responses = median(a$changed_altered), top_clean = sum(ct), top_altered = sum(at),
    gained_top = sum(!ct & at), lost_top = sum(ct & !at),
    median_effect_shift_pp = median(a$estimate_altered[ok] - a$estimate_clean[ok]))
}))
write.csv(altered_pairs, file.path(out, "paired_alterations.csv"), row.names = FALSE)
for (unit in c("participant", "item")) {
  id <- if (unit == "participant") "one_person_per_arm" else "one_item_per_arm"
  a <- rows[rows$id == id & rows$unit == unit, ]
  stopifnot(all(a$attempted == 2L & a$no_support == 2L & a$estimated == 0L))
}

clean <- subset(metrics, unit == "participant" & is.finite(truth))
panels <- do.call(rbind, lapply(c("interval", "coverage"), function(metric) {
  data.frame(id = clean$id, engine = clean$engine, metric,
    value = clean[[paste0(metric, "_rate")]], lo = clean[[paste0(metric, "_lo")]], hi = clean[[paste0(metric, "_hi")]])
}))
labels <- c("Balanced, 4 pp", "Balanced, null", "4 participants", "4 items",
  "4 participants across arms", "4 items across arms", "1 participant per arm", "1 item per arm",
  "Incomplete and missing", "Near floor", "Near ceiling", "Near guessing floor")
panels$scenario <- factor(panels$id, levels = rev(cases$id[cases$altered == "none"]), labels = rev(labels))
panels$metric <- factor(panels$metric, levels = c("interval", "coverage"),
  labels = c("Studies yielding an interval", "Intervals covering the true effect"))
panels$engine <- factor(panels$engine, levels = c("bayes_laplace", "cpp_laplace"),
                        labels = c("Regularized Laplace", "Unpenalized Laplace"))
pd <- position_dodge(width = .50, orientation = "y")
p <- ggplot(panels, aes(value, scenario, colour = engine, shape = engine)) +
  geom_vline(data = tail(panels["metric"], 1L), aes(xintercept = .95),
             colour = "grey50", linetype = "dashed") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = .18, orientation = "y", position = pd) +
  geom_point(position = pd, size = 2) + facet_wrap(~metric, nrow = 1, scales = "free_x") +
  scale_x_continuous(labels = function(x) paste0(round(100*x), "%")) +
  scale_colour_manual(values = c("#175c88", "#af4b1c")) +
  labs(x = NULL, y = NULL, colour = NULL, shape = NULL,
       caption = "1,024 simulated studies per condition. Bars show pointwise 95% Wilson Monte Carlo intervals.") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(file.path(out, "interval-performance.png"), p, width = 10, height = 5.8, dpi = 180)

# Independent full-data check. Use a centered numeric covariate, a glmer
# likelihood fit, and direct 1D numerical integration for the marginal contrast.
# Keep separated or nonconvergent fits in the failure counts.
reference_ids <- c("balanced", "sparse", "floor", "guessing_floor")
streams <- glmmplanr:::make_lecuyer_streams(20261210L, 128L)
reference <- do.call(rbind, lapply(reference_ids, function(id) {
  s <- cases[cases$id == id, ]
  d <- design_crossed(list(arm = c("A", "B")), allocation = s$allocation,
    items_per_subject = if (!is.na(s$presented)) s$presented, item_seed = 37L,
    attrition = s$missing, participant_dropout = s$dropout)
  g <- calibrate_dgp(d, c(s$p0, s$p1), chance = s$chance, subj_sd = .7, item_sd = .7)
  population_probs <- vapply(drop(d$X_cells %*% coef(g)), function(eta) {
    integrate(function(z) (s$chance + (1 - s$chance) * plogis(eta + sqrt(2) * .7 * z)) *
      dnorm(z), -Inf, Inf, rel.tol = 1e-10)$value
  }, numeric(1))
  stopifnot(max(abs(population_probs - c(s$p0, s$p1))) < 1e-8)
  sched <- generate_design_schedule(d, s$people, s$items)
  do.call(rbind, lapply(seq_along(streams), function(i) {
    tr <- glmmplanr:::with_rng_stream(streams[[i]], simulate_dgp_data(g, schedule = sched))
    tr$z <- as.numeric(tr$arm == "B") - .5
    result <- data.frame(id, rep_id = i, trials = nrow(tr), status = "no_support", singular = NA, estimate = NA_real_)
    cells <- table(tr$arm, factor(tr$y, levels = 0:1))
    if (any(rowSums(cells) == 0)) return(result)
    if (any(cells == 0)) { result$status <- "separation"; return(result) }
    fit <- tryCatch(suppressMessages(suppressWarnings(lme4::glmer(y ~ z + (1 | subj_id) + (1 | item_id),
      data = tr, family = mafc_binomial(s$chance), control = lme4::glmerControl(optimizer = "bobyqa")))),
      error = function(e) NULL)
    if (is.null(fit)) { result$status <- "fit_error"; return(result) }
    result$singular <- lme4::isSingular(fit)
    msgs <- fit@optinfo$conv$lme4$messages
    if (any(fit@optinfo$conv$opt != 0) || any(!grepl("boundary \\(singular\\)", msgs)) ||
        any(!is.finite(lme4::fixef(fit)))) { result$status <- "nonconverged"; return(result) }
    b <- lme4::fixef(fit)
    sd_re <- sqrt(sum(as.data.frame(lme4::VarCorr(fit))$vcov))
    contrast <- function(z) (1 - s$chance) * (plogis(b[1] + b[2]/2 + z * sd_re) -
      plogis(b[1] - b[2]/2 + z * sd_re)) * dnorm(z)
    result$status <- "estimated"
    result$estimate <- 100 * integrate(contrast, -Inf, Inf, rel.tol = 1e-9)$value
    result
  }))
}))
paired_ref <- merge(reference, paired, by = key)
stopifnot(nrow(paired_ref) == 512L, all(paired_ref$trials == paired_ref$n_used_reg))
write.csv(paired_ref[c(key, "trials", "status", "singular", "estimate", "full_status_reg",
  "estimate_reg", "full_status_ml", "estimate_ml")], file.path(out, "glmer_reference.csv"), row.names = FALSE)
