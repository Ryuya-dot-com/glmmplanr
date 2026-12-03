# Render the two published benchmarks from their archived summary rows.
# From the repository root, run Rscript --vanilla validation/design_plots.R
library(glmmplanr)
library(ggplot2)
out <- "validation/design_plots"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
direct_rows <- read.csv("validation/fixed_word_direct.csv")
sizes <- c("n_reference", "n_comparison", "words_a", "words_b")
designs <- unique(direct_rows[sizes])
# Each archived layout was evaluated by a separate single-candidate call.
# Give the combined panels unique IDs while preserving their original rates.
designs$design_id <- paste("Design", seq_len(nrow(designs)))
layout_key <- function(x) do.call(paste, x[sizes])
direct_rows$design_id <- designs$design_id[match(layout_key(direct_rows), layout_key(designs))]
direct <- structure(list(designs = designs, summary = direct_rows,
  settings = list(width_pp = 8), handoff = data.frame(comparison = "gap filling minus paired association")),
  class = c("glmmplanr_fixed_word", "list"))

# These settings and allocations are recorded in independent_meta_design.R.
archive <- subset(read.csv("validation/independent_meta_design.csv"), scale == "pp")
allocation <- list("Twelve sites" = data.frame(n_subj = rep(60L, 12), n_item = 24L),
                   "Eight sites" = data.frame(n_subj = rep(90L, 8), n_item = 48L))
plans <- lapply(allocation, function(d) {
  d$scheduled_trials <- d$n_subj * d$n_item
  s <- archive[archive$n_studies == nrow(d), ]
  stopifnot(nrow(s) == 2L, all(s$scheduled_trials == sum(d$scheduled_trials)))
  structure(list(studies = d, summary = s, spec = list(scale = "pp", alpha = .05,
    mc_conf_level = .95, criterion = "joint", ci_width = 8)), class = c("glmmplanr_meta_design", "list"))
})
for (condition in c("planned", "null")) {
  direct_plot <- plot(direct, condition)
  meta_plot <- plot_meta_designs(plans, condition)
  for (i in seq_len(nrow(designs))) {
    a <- direct_rows[direct_rows$design_id == designs$design_id[i] & direct_rows$condition == condition, ]
    p <- subset(direct_plot$data, candidate == levels(candidate)[i])
    stopifnot(p$count[p$metric == "Usable interval"] == a$valid,
              p$denominator[grepl("^Coverage", p$metric)] == a$valid)
  }
  expected <- vapply(plans, function(x) x$summary$detection[x$summary$condition == condition], numeric(1))
  actual <- subset(meta_plot$data, metric %in% c("Detection", "Type I error"))$rate
  stopifnot(isTRUE(all.equal(unname(expected), actual)))
  ggsave(file.path(out, paste0("fixed-word-", condition, ".png")), direct_plot,
         width = 9, height = 5.2, dpi = 145, bg = "white")
  ggsave(file.path(out, paste0("synthesis-", condition, ".png")), meta_plot,
         width = 9, height = 3, dpi = 145, bg = "white")
}
