# Run from the repository root with glmmplanr 0.1.3 installed.
# These are case-specific figures. No new fits or simulated rates are generated.
library(glmmplanr)
library(ggplot2)
font <- Sys.getenv("PILOT_FONT", "Hiragino Sans")
ink <- "#18384A"
# Keep labels in the darker part of viridis for contrast against white.
teal <- "#2A788E"
blue <- "#414487"
purple <- "#440154"
theme_case <- theme_minimal(base_size = 12, base_family = font) +
  theme(text = element_text(colour = ink), axis.title.y = element_blank(),
    panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "#E4EBEE"),
    axis.text.y = element_text(colour = ink, size = 11, lineheight = 1.25, margin = margin(r = 10)),
    axis.text.x = element_text(colour = ink), axis.title.x = element_text(margin = margin(t = 8)),
    plot.title.position = "plot", plot.caption.position = "plot",
    plot.title = element_text(face = "bold", size = 18, margin = margin(b = 7)),
    plot.subtitle = element_text(size = 11.5, margin = margin(b = 13)),
    plot.caption = element_text(colour = "#405D6A", size = 10, hjust = 0,
      lineheight = 1.35, margin = margin(t = 13)), plot.margin = margin(18,22,17,20),
    legend.position = "bottom", legend.title = element_blank())
save_case <- function(p, id, height = 5.6) {
  ggsave(file.path("validation/figures", paste0(id, ".png")), p, device = ragg::agg_png,
    width = 10.5, height = height, dpi = 150, bg = "white")
}

# Read the actual ggplot data from each isolated rate plot. These four examples
# use the same confidence level and failure policy. Score coverage only under
# the planned condition, the one to which the coverage floor applies.
study <- readRDS("validation/pilot_selection.rds")
cases <- c(readRDS("validation/allocation_evidence.rds")["fitted"], study$validation)
specs <- lapply(cases, function(v) attr(v, "validation_settings"))
stopifnot(identical(names(cases), c("fitted","80x48","200x48","80x120")))
decision <- c("達成" = teal, "未確定" = blue, "未達" = purple)
rate_chart <- function(metric, title, subtitle, axis, nominal = NULL) {
  rows <- do.call(rbind, lapply(seq_along(cases), function(i) {
    v <- cases[[i]]
    s <- specs[[i]]
    null <- metric == "false_positive"
    cover <- metric == "coverage"
    j <- if (null) 1L else 2L
    n <- if (cover) v$n_valid[j] else v$nsim[j]
    stopifnot(identical(v$condition, c("null", "planned")), s$null_verified, s$alpha == .05,
      all(v$n_valid == v$nsim), round(v$true_target[2], 2) == if (i == 1) -17.65 else -10,
      s$failure_policy == "effective", s$mc_conf_level == .95, n == 1024L)
    d <- plot(v, metric = metric)$data
    if (cover) d <- d[2L, ]
    k <- round(d$rate * n)
    stopifnot(nrow(d) == 1L, k > 0, k < n, abs(k/n - d$rate) < 1e-10,
      max(abs(prop.test(k, n, correct = FALSE)$conf.int - c(d$lo, d$hi))) < 1e-10)
    limit <- switch(metric, power = s$power_min, false_positive = s$limits[["max_null_detection"]],
                    coverage = s$limits[["min_coverage"]])
    pass <- if (null) d$hi <= limit else d$lo >= limit
    fail <- if (null) d$lo > limit else d$hi < limit
    status <- if (pass) "達成" else if (fail) "未達" else "未確定"
    data.frame(y = 5-i, design = sprintf("%d人 × %d項目\n%s", s$n_subj, s$n_item,
      if (i == 1) "推定差 −17.65 pt" else "想定差 −10 pt"),
      n, k, rate = d$rate, lo = d$lo, hi = d$hi, limit, status)
  }))
  stopifnot(all(rows$limit == switch(metric, power = .8, false_positive = .075, coverage = .925)))
  # Exact plug-in binomial mass function of the proportion on a repeated run.
  # Equal peak heights are for comparison. Only the Wilson bounds drive decisions.
  hills <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
    r <- rows[i, ]
    counts <- 0:r$n
    mass <- dbinom(counts, r$n, r$rate)
    stopifnot(abs(sum(mass) - 1) < 1e-10, counts[which.max(mass)] == r$k)
    x <- counts / r$n
    keep <- x >= min(axis) & x <= max(axis) & mass > 1e-6 * max(mass)
    stopifnot(sum(mass[!keep]) < .0001)
    data.frame(x = x[keep], y = r$y, h = 1.38*mass[keep]/max(mass), status = r$status)
  }))
  rows$note <- with(rows, sprintf("%.1f%%　%s\n%d / %d    [%.2f, %.2f]", 100*rate, status,
    k, n, 100*lo, 100*hi))
  ridges <- list(
    geom_ribbon(data = hills, aes(x, ymin = y, ymax = y + h, group = y,
      fill = status), alpha = .28),
    geom_line(data = subset(hills, h >= .02), aes(x, y + h, group = y, colour = status),
              linewidth = .74))
  for (ridge in c(TRUE, FALSE)) {
    caption <- if (ridge) paste0(
      "点と横線は推定値と95% Wilson区間。山は観測割合を使い、同じ分母で再計算した場合の二項分布を示す。\n",
      "各山の高さは最大値をそろえた。判定は破線と区間端を比較。pt はパーセントポイント。") else
      "点は推定値、横線は点ごとの95% Wilson区間。破線と区間端を比較。pt はパーセントポイント。"
    p <- ggplot() +
      geom_hline(yintercept = 1:4, colour = "#BFCFD6", linewidth = .35) +
      (if (ridge) ridges) +
      scale_fill_manual(values = decision, guide = "none") +
      scale_colour_manual(values = decision, guide = "none") +
      geom_vline(xintercept = rows$limit[1], colour = ink, linewidth = .65, linetype = "dashed") +
      geom_errorbar(data = rows, aes(xmin = lo, xmax = hi, y = y), orientation = "y",
                    colour = ink, linewidth = .92, width = .11) +
      geom_point(data = rows, aes(rate, y, fill = status), colour = "white", shape = 21,
                 size = 3.1, stroke = .65) +
      geom_text(data = rows, aes(x = Inf, y = y, label = note, colour = status),
                family = font, hjust = -.08, size = 3.75, lineheight = 1.25) +
      scale_x_continuous(breaks = axis, labels = scales::label_percent(accuracy = 1)) +
      scale_y_continuous(breaks = rows$y, labels = rows$design) +
      coord_cartesian(xlim = range(axis), ylim = c(.65,5.55), expand = FALSE, clip = "off") +
      labs(title = title, subtitle = subtitle, x = NULL, caption = caption) +
      theme_case + theme(plot.margin = margin(20,198,17,20))
    if (!is.null(nominal)) p <- p + geom_vline(xintercept = nominal, colour = "#596D84", linetype = "dotted")
    save_case(p, if (ridge) metric else paste0(metric, "_interval"))
  }
  invisible(rows)
}
power <- rate_chart("power", "検出力　想定した差を検出できるか",
  "効果ありの全反復が分母。95%区間の下限が80%以上なら達成。", seq(.4, 1, .1))
false_positive <- rate_chart("false_positive", "偽陽性率　差がゼロでも検出してしまうか",
  "全行とも真の差はゼロ。帰無条件の全反復が分母。点線は名目5%、破線は許容上限7.5%。",
  seq(0, .12, .02), .05)
coverage <- rate_chart("coverage", "被覆率　推定した区間が真の差を含むか",
  "効果ありで有効な区間が分母。点線は名目95%。破線は今回の許容下限92.5%。",
  seq(.86, 1, .02), .95)
stopifnot(identical(power$k, c(959,553,586,860)), identical(false_positive$k, c(60,57,68,44)),
          identical(coverage$k, c(959,960,943,963)))

# Retain the wrong-sign pilots in the distributions. Singular pilots have no
# convertible fitted effects or variances, and are reported beside each row.
all_pilots <- study$pilots
pilots <- subset(all_pilots, status != "singular")
stopifnot(nrow(all_pilots) == 288, all(table(all_pilots$group) == 96),
          all(is.finite(pilots$effect)), all(is.finite(pilots$item_sd)),
          identical(as.integer(table(pilots$group)), c(85L,74L,96L)),
          sum(pilots$effect >= 0) == 25, length(unique(all_pilots$seed)) == 288)
pilots$design <- factor(pilots$group, 1:3, c("24人 × 24項目","72人 × 8項目","72人 × 24項目"))
pilots$y <- 4 - pilots$group
pal <- c(purple, teal, "#22A884")
truth <- specs[[2]]$spec
bw <- bw.nrd0(pilots$effect)
stopifnot(abs(truth$true_effect_target + 10) < 1e-8)
groups <- split(pilots, pilots$design)
samples <- do.call(rbind, lapply(groups, function(z) {
  den <- density(z$effect, bw = bw, from = -58, to = 30, n = 512)
  data.frame(x = den$x, h = den$y, y = z$y[1], design = z$design[1])
}))
samples$h <- 1.45*samples$h / max(samples$h)
row_labels <- vapply(groups, function(z) sprintf("%s\n有効 %d / 96　逆方向 %d",
  as.character(z$design[1]), nrow(z), sum(z$effect >= 0)), "")
p <- ggplot() +
  geom_hline(yintercept = 1:3, colour = "#C4D1D7") +
  geom_ribbon(data = samples, aes(x, ymin = y, ymax = y + h, group = design, fill = design),
              alpha = .34) +
  geom_line(data = subset(samples, h > .004), aes(x, y + h, group = design, colour = design),
            linewidth = .85) +
  geom_vline(xintercept = -10, linetype = "dashed", linewidth = .6, colour = ink) +
  geom_vline(xintercept = 0, linewidth = .55, colour = "#6A7881", linetype = "dotted") +
  geom_segment(data = pilots, aes(x = effect, xend = effect, y = y - .086, yend = y - .01,
      colour = design), linewidth = .38, alpha = .64) +
  scale_fill_manual(values = pal, guide = "none") + scale_colour_manual(values = pal, guide = "none") +
  scale_y_continuous(breaks = 3:1, labels = unname(row_labels), limits = c(.75,4.55), expand = c(0,0)) +
  scale_x_continuous(breaks = seq(-50,20,10), expand = c(0,0)) +
  labs(title = "予備調査で推定する効果は、どのくらいばらつくか",
    subtitle = "破線は母集団の差 −10 ポイント。点線を越えて右に出ると、推定した差の向きが逆になる。",
    x = "肯定率の推定差（自己 − 他者、パーセントポイント）",
    caption = sprintf(paste0("短い縦線は予備調査1件。全288件のうち特異な適合33件を除き、推定差が逆方向の25件は含めた。\n",
      "各群の面積を1にそろえた密度推定。共通の帯域幅は %.2f ポイント。上の2群はどちらも576回答。"), bw)) + theme_case
save_case(p, "pilot_effect")

# Two-dimensional diagnostic of actual pilot fits and resulting choices.
pilots$outcome <- factor(ifelse(is.na(pilots$both), "なし",
  ifelse(pilots$both == "80x120", "検出力達成・採用保留", "検出力未達")),
  c("なし","検出力未達","検出力達成・採用保留"))
stopifnot(identical(as.integer(table(pilots$outcome)), c(216L,13L,26L)),
          all(pilots$both[!is.na(pilots$both)] %in% names(study$validation)),
          identical(power$status[-1], c("未達","未達","達成")))
p <- ggplot(pilots[order(pilots$outcome), ], aes(effect, item_sd)) +
  geom_vline(xintercept = -10, linetype = "dashed", colour = ink) +
  geom_hline(yintercept = truth$dgp$tau_item[1], linetype = "dashed", colour = ink) +
  geom_point(aes(shape = outcome, colour = outcome, size = outcome), alpha = .86) +
  facet_wrap(~design, nrow = 1) +
  scale_colour_manual(values = c("#8D9FAC",purple,teal)) +
  scale_size_manual(values = c(1.7,3,3), guide = "none") +
  scale_shape_manual(values = c(16,17,15)) +
  scale_x_continuous(breaks = seq(-40,10,10)) +
  labs(title = "推定した効果と項目間のばらつきを一緒に見る",
    subtitle = "点は予備調査1件。推定差と半減した差の両方で候補を選び、真の条件で検出力を再確認した。",
    x = "肯定率の推定差（パーセントポイント）", y = "項目別切片の標準偏差（ロジット）",
    caption = paste0("破線の交点は母集団の差 −10 ポイントと項目別切片の標準偏差1.03。特異な適合33件は表示対象外。\n",
      "「なし」は選択しなかった例。検出力を達成した配分も、被覆率の下限が基準に達せず採用は保留。")) +
  theme_case + theme(axis.title.y = element_text(size = 11, angle = 90, margin = margin(r = 8)),
    strip.text = element_text(face = "bold", size = 12),
    panel.grid.major.y = element_line(colour = "#E4EBEE"))
save_case(p, "pilot_joint", 5.8)

# Empirical CDF of the analysis interval widths, preserving paired response sets.
paired <- readRDS("validation/monaghan/paired_analysis.rds")
half <- subset(paired, condition == "half")
a <- subset(half, specification == "slopes")
b <- subset(half, specification == "intercepts")
stopifnot(nrow(a) == 1024, identical(a$pair,b$pair), identical(a$response,b$response),
  all(half$valid), sum(a$covered) == 952, sum(b$covered) == 739)
half$width <- half$upper - half$lower
half$model <- factor(half$specification, c("slopes","intercepts"), c("傾きあり","切片のみ"))
curves <- do.call(rbind, lapply(split(half, half$model), function(z) {
  x <- c(.26,sort(z$width),.78)
  stopifnot(!is.unsorted(x))
  data.frame(x, y = ecdf(z$width)(x), model = z$model[1])
}))
p <- ggplot(curves, aes(x, y, colour = model, linetype = model)) +
  geom_step(linewidth = 1.05) +
  scale_colour_manual(values = c(teal,purple)) +
  scale_linetype_manual(values = c("solid","longdash")) +
  scale_y_continuous(labels = scales::label_percent(), breaks = seq(0,1,.25)) +
  labs(title = "狭い区間で、どれだけ真の効果を捉えたか",
    subtitle = "語彙学習の240人 × 64語。交互作用を掲載値の半分とし、同じ1,024組の回答に2モデルを適合した。",
    x = "推定した95%区間の幅（ロジット）", y = "その幅以下の割合",
    caption = paste0("幅の中央値は傾きありで0.541、切片のみで0.317。被覆率はそれぞれ93.0%（952件）と72.2%（739件）。\n",
      "横軸に許容幅を決め、曲線の高さから達成割合を読む。推定精度の判断には被覆率も必要。")) +
  theme_case + theme(axis.title.y = element_text(angle = 90, size = 11, margin = margin(r=8)),
    panel.grid.major.y = element_line(colour = "#E4EBEE"))
save_case(p, "interval_width")

# The slider reads the empirical step functions on a hundredth-of-a-logit grid.
widths <- 30:70 / 100
attainment <- function(z) vapply(widths, function(w) sum(z$upper - z$lower <= w), 0L)
counts <- data.frame(widths, slopes = attainment(a), intercepts = attainment(b))
stopifnot(counts$slopes[26] == 600, counts$intercepts[26] == 1024,
          all(diff(counts$slopes) >= 0), all(diff(counts$intercepts) >= 0))
# Pair the two decisions for each pilot before counting transitions. Preserve
# nonselection, including singular fits, as an explicit fourth category.
choice <- function(x) factor(ifelse(is.na(x), "none", x),
                             levels = c(names(study$validation), "none"))
transitions <- lapply(split(all_pilots, all_pilots$group), function(z) {
  t <- table(choice(z$fitted), choice(z$both))
  stopifnot(sum(t) == 96, all(t[lower.tri(t)] == 0))
  matrix(as.integer(t), nrow = 4)
})
stopifnot(identical(transitions[[2]][1, ], c(5L,6L,10L,6L)))
values <- list(power = power, false_positive = false_positive, coverage = coverage,
               counts = counts, transitions = unname(transitions))
writeLines(paste0("const results = ", jsonlite::toJSON(values, digits = NA), ";"),
           "validation/figures/data.js", useBytes = TRUE)
