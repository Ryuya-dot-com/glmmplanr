# Local Japanese illustration of the pilot experiment. No simulation or model fitting.
library(glmmplanr)
library(ggplot2)
font <- Sys.getenv("PILOT_FONT", "Hiragino Sans")
ink <- "#173450"
base <- theme_minimal(base_family = font, base_size = 12) +
  theme(text = element_text(colour = ink), panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "#E3ECF0"),
    plot.title.position = "plot", plot.caption.position = "plot",
    plot.title = element_text(size = 19, face = "bold", margin = margin(b = 7)),
    plot.subtitle = element_text(size = 11.5, margin = margin(b = 16)),
    strip.text = element_text(size = 12, face = "bold", colour = ink, margin = margin(9, 0, 9, 0)),
    strip.background = element_rect(fill = "#E9F1F5", colour = NA),
    axis.text.y = element_text(size = 11.5, colour = ink, lineheight = 1.25, margin = margin(r = 11)),
    axis.text.x = element_text(colour = ink), panel.spacing = grid::unit(1.4, "lines"),
    plot.caption = element_text(hjust = 0, size = 10.5, colour = "#455F75", lineheight = 1.35,
      margin = margin(t = 15)), plot.margin = margin(22, 24, 19, 23))
save_plot <- function(p, name, h) ggsave(file.path("validation", name), p, width = 12,
  height = h, bg = "white", device = ragg::agg_png, dpi = 144)

# Keep each validation intact. The earlier fitted effect is a separate scenario.
study <- readRDS("validation/pilot_selection.rds")
cases <- c(readRDS("validation/allocation_evidence.rds")["fitted"], study$validation)
metrics <- c("検出率　下限 80%以上", "偽陽性率　上限 7.5%以下", "被覆率　下限 92.5%以上")
labels <- c(hold = "保留", revise = "見直し", meets_limits = "基準達成")
rows <- do.call(rbind, lapply(cases, function(x) {
  s <- summary(x)
  cfg <- attr(x, "validation_settings")
  stopifnot(cfg$null_verified, cfg$power_min == .8, cfg$mc_conf_level == .95,
    all(x$nsim == 1024), all(x$n_valid == 1024), cfg$limits[["min_coverage"]] == .925,
    cfg$limits[["max_null_detection"]] == .075, cfg$limits[["min_valid_rate"]] == .9)
  data.frame(label = sprintf("%d人 × %d項目\n差 −%s pt   %s", s$n_subj, s$n_item,
      format(round(abs(s$true_target), 2)), labels[[s$decision]]),
    metric = factor(metrics, metrics), rate = c(rev(x$detection), x$coverage[2]),
    lo = c(s$detection_lo, s$null_detection_lo, s$coverage_lo),
    hi = c(s$detection_hi, s$null_detection_hi, s$coverage_hi),
    limit = c(.8, .075, .925), upper = c(FALSE, TRUE, FALSE))
}))
rows$y <- match(rows$label, rev(unique(rows$label)))
rows$mid <- with(rows, (ave(lo, metric, FUN = min) + ave(hi, metric, FUN = max)) / 2)
rows$state <- with(rows, ifelse(ifelse(upper, hi <= limit, lo >= limit), "達成",
  ifelse(ifelse(upper, lo > limit, hi < limit), "未達", "未確定")))
rows$note <- with(rows, sprintf("%.1f%%  [%.2f, %.2f]   %s", 100*rate, 100*lo, 100*hi, state))
p <- ggplot(rows, aes(rate, y, colour = state)) +
  facet_grid(cols = vars(metric), scales = "free_x") +
  geom_vline(data = unique(rows[c("metric", "limit")]), aes(xintercept = limit),
    colour = "#53697D", linetype = "dashed") +
  geom_segment(aes(x = lo, xend = hi, y = y + .13, yend = y + .13), linewidth = 1.2) +
  geom_point(aes(y = y + .13), size = 3.4) +
  geom_label(aes(x = mid, y = y - .20, label = note), family = font, size = 3.8,
    linewidth = 0, label.padding = grid::unit(.12, "lines")) +
  scale_x_continuous(labels = scales::label_percent(accuracy = 1), n.breaks = 4,
    expand = expansion(mult = .09)) +
  scale_y_continuous(breaks = 1:4, labels = rev(unique(rows$label)), limits = c(.48, 4.55)) +
  scale_colour_manual(values = c("達成" = "#2A788E", "未確定" = "#414487", "未達" = "#440154"),
    guide = "none") +
  labs(x = NULL, y = NULL, title = "肯定率の差を小さく見積もると、必要な配分はどう変わるか",
    subtitle = "上段は予備調査の推定差。下の3段は差を −10 ポイントに固定し、参加者数と項目数を変えた結果。",
    caption = paste0("点は推定値、横線とカッコは点ごとの95% Wilson区間、破線は今回の判断基準。列ごとに横軸の範囲が異なる。\n",
      "各配分で効果あり・なしを各1,024回検証。すべて有効で、有効率90%以上の条件を満たした。pt はパーセントポイント。")) + base
save_plot(p, "pilot_reference.png", 6.4)

choices <- read.csv("validation/pilot_choices.csv")
stopifnot(all(choices$pilots == 96L), nrow(choices) == 6)
choices$label <- with(choices, sprintf("%d人 × %d項目\n%s 回答", people, items,
  format(people * items, big.mark = ",", trim = TRUE)))
choices$y <- match(choices$label, rev(unique(choices$label)))
choices$policy <- factor(choices$rule, c("fitted", "both"),
  c("推定した効果で選ぶ", "効果が半分でも目標を満たす場合に選ぶ"))
choices$note <- with(choices, sprintf("候補あり  %d / 96  （%.1f%%）    うち目標未達  %d件",
  selected, 100 * selected / pilots, below))
p <- ggplot(choices, aes(selected / pilots, y, colour = policy)) +
  facet_grid(cols = vars(policy)) +
  geom_segment(aes(x = selection_lo, xend = selection_hi, y = y + .13, yend = y + .13),
    linewidth = 1.25) +
  geom_point(aes(y = y + .13), size = 3.5) +
  geom_label(aes(x = .5, y = y - .20, label = note), size = 3.9, linewidth = 0,
    label.padding = grid::unit(.12, "lines"), family = font, colour = ink) +
  scale_y_continuous(breaks = 1:3, labels = rev(unique(choices$label)), limits = c(.5, 3.5)) +
  scale_x_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1),
    breaks = 0:4 / 4) +
  scale_colour_manual(values = c("#440154", "#2A788E"), guide = "none") +
  labs(x = NULL, y = NULL, title = "予備調査から本研究の候補を選べた割合",
    subtitle = "各行で同じ96件の予備調査に二つの選び方を適用。上の2行は総回答数が同じで、参加者と項目の配分が異なる。",
    caption = paste0("点と横線は全予備調査のうち候補が残った割合と95% Wilson区間。推定失敗や効果の向きが逆の例も分母に含む。\n",
      "目標未達は、真の差を −10 ポイントとした別の検証で検出率の95%区間の上限も80%に届かなかった配分を選んだ件数。")) + base
save_plot(p, "pilot_choices.png", 5.7)
