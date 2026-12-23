# Worked examples for glmmplanr

These four examples illustrate how participant and item counts interact across common binary-response designs. Replication counts are kept modest so the scripts run quickly; confirm any candidate design on a fresh random seed with a larger simulation budget before data collection.

The first and third examples use saved simulation results. Their code gives the original slope SDs explicitly. The second example uses independent random streams for the null and planned effects.

To explore the examples that match your installed version, open the gallery in R.

```r
browseURL(system.file("gallery", "index.html", package = "glmmplanr"))
```

| Section | Design | Main functions | Result in this example |
|---|---|---|---|
| [1. Three-choice Latin square](#latin-square-3afc) | Counterbalanced $2 \times 2$ design, $g = 1/3$, separate 80% targets for power and CI width $\le 12$ pp | `design_crossed()`, `cell_probs_from_diffs()`, `calibrate_dgp()`, `specify_target()`, `optimize_sample_size()` | $52 \times 28$ selected under balanced rule (power 88.9%, mean width 11.23 pp) |
| [2. Marginal calibration and incomplete blocks](#incomplete-block-calibration) | Two-arm design, 16 of 32 items per participant, 4% dropout, 5% trial missingness | `design_crossed(items_per_subject = 16)`, `check_dgp()`, `validate_design_point()` | $96 \times 32$ gives 75.7% power [68.0%, 82.1%]. The 80% target remains unresolved at $n = 140$ |
| [3. Items grouped by passage](#passage-testlets) | Four 4AFC items per reading passage ($g = 0.25$), passage and reader-by-passage variance, +6 / +8 / +10 pp scenarios | `design_crossed()`, `scenario_dgps()`, `report_plan()` | $50 \times 40$ at +8 pp; $72 \times 48$ across all scenarios (unresolved under 200-rep check at +6 pp) |
| [4. Rasch item calibration](#rasch-calibration) | Random-item recovery vs. a fixed 16-item bank with $\pm 3.0$ logit anchor items | `plan_rasch(bank = "sampled")`, `plan_rasch(bank = "fixed")` | Random-item passes at $120 \times 24$ or $90 \times 36$; fixed bank requires 180 examinees (MML) for worst-item error $\le 0.60$ |

## 1. Three-choice Latin square {#latin-square-3afc}

A vocabulary experiment crosses incidental versus intentional exposure with massed versus distributed spacing across four counterbalanced lists. Each trial is a three-choice test (`chance = 1/3`). We look for combinations of participants and items that reach 80% power to detect a 9 percentage-point exposure difference and at least 80% probability of obtaining a 95% confidence interval no wider than 12 percentage points.

```r
library(glmmplanr)

des1 <- design_crossed(
  factors = list(
    exposure = c("incidental", "intentional"),
    spacing  = c("massed", "distributed")
  ),
  allocation = "latin_square",
  contrast   = "sum",
  attrition  = 0.05
)

probs1 <- cell_probs_from_diffs(
  des1,
  baseline_prob = 0.64,
  effects_pp    = c(exposure = 9, spacing = 5, "exposure:spacing" = 3)
)

dgp1 <- calibrate_dgp(
  des1,
  cell_probs      = probs1,
  chance          = 1 / 3,
  subj_sd = c(convert_scale(to = "sd", c(0.45, 0.84), chance = 1/3), rep(0.25, 3L)),
  item_sd = c(convert_scale(to = "sd", c(0.46, 0.85), chance = 1/3), rep(0.25, 3L)),
  corr_structure  = 0.15
)

spec1 <- specify_target(
  dgp1,
  effect         = "exposure",
  scale          = "pp",
  criterion      = "both",
  power_min      = 0.80,
  ci_width       = 12.0,
  prob_se_method = "joint_delta",
  engine         = "bayes_laplace"
)

res1 <- optimize_sample_size(
  spec1,
  n_subj_range = c(24, 80),
  n_item_range = c(16, 48),
  prefer       = "balanced",
  method       = "grid",
  nsim_final   = 180,
  workers      = 1L,
  seed         = 810101,
  control      = plan_control(stage = "search", nsim_topup = 80L)
)

plot(res1, type = "contour", metric = "power")
plot(res1, type = "pareto")
```

**Figure 1**

*Detection and Precision in the Three-Choice Study*

![Power surface and non-dominated Pareto frontier](figures/gallery_01_latin_square_3afc.png)

*Note.* Each pair was simulated 180 times. An independent follow-up used 80 studies for borderline pairs. The diamond marks the balanced choice.

Each heatmap shows the observed rate at each allocation. White dots identify designs that passed both lower-bound checks. At 48 participants and 20 items, estimated power reaches 82.2%, yet none of the 180 simulated intervals are narrow enough to meet the width requirement.

The right panel shows the seven non-dominated allocations that clear both lower-bound checks. Under `prefer = "balanced"`, the search selects 52 participants and 28 items (1,456 scheduled trials), where power and width attainment are each 88.9% (97.5% Wilson interval 82.5%–93.1%) and mean 95% interval width is 11.23 percentage points. Seven borderline grid points received an independent top-up of 80 replications using a two-stage 97.5% Wilson interval without simultaneous adjustment across the full lattice. Confirm the selected pair on a fresh seed with `validate_design_point()` before recruitment.

## 2. Marginal calibration and incomplete blocks {#incomplete-block-calibration}

When participant and item random intercepts vary substantially ($\text{SD}_{\text{subj}} = 1.05$, $\text{SD}_{\text{item}} = 0.80$), averaging over the logistic link pulls marginal cell probabilities toward 0.50. Passing `qlogis(c(0.60, 0.72))` directly as a conditional slope ($\beta = 0.539$) implies a population-averaged difference of +9.5 percentage points rather than the intended +12.0 points. `calibrate_dgp()` solves for the conditional coefficient ($\beta = 0.708$) that recovers 60.0% versus 72.0% on the marginal scale.

The example below pairs this calibration with a two-arm between-participant design in which each person completes 16 items sampled from a 32-item bank, allowing for 4% whole-participant dropout and 5% random trial missingness.

```r
des2 <- design_crossed(
  factors             = list(arm = c("control", "intervention")),
  allocation          = "between_subj",
  between_subj        = "arm",
  contrast            = "treatment",
  items_per_subject   = 16L,
  attrition           = 0.05,
  participant_dropout = 0.04,
  item_seed           = 402L
)

dgp2 <- calibrate_dgp(
  des2,
  cell_probs     = c(control = 0.60, intervention = 0.72),
  chance         = 0,
  subj_sd        = 1.05,
  item_sd        = 0.80,
  slope_sd_ratio = 0,
  corr_structure = 0
)

spec2 <- specify_target(
  dgp2,
  effect         = "arm",
  scale          = "pp",
  criterion      = "power",
  power_min      = 0.80,
  prob_se_method = "joint_delta",
  engine         = "bayes_laplace"
)

validate_design_point(spec2, n_subj = 96, n_item = 32, nsim = 140, seed = 820030)
```

**Figure 2**

*Marginal Calibration and Fixed-Design Validation*

![Marginal calibration and fixed-design validation](figures/gallery_02_incomplete_block_dgp.png)

*Note.* Intervals show 95% Wilson bounds for 140 simulated studies per condition. Horizontal lines mark 5%, 80% and 95%.

At 96 participants (1,536 scheduled trials before dropout and missingness), 106 of 140 simulated studies detected the effect (75.7%, 95% Wilson interval 68.0% to 82.1%). Planned coverage was 93.6%. Under the null, 6 of 140 studies yielded false positives (4.3%). The power interval spans 80%, so this allocation remains unresolved.

## 3. Items grouped by passage {#passage-testlets}

In reading and listening studies, several comprehension items often share a passage (`testlet`, Wang & Wilson, 2005). Omitting passage variance and reader-by-passage dependence understates standard errors. Here four 4AFC items (`chance = 0.25`) are nested within each passage, and candidate designs are compared across +6, +8, and +10 percentage-point gains from marginal glossing.

```r
des3 <- design_crossed(
  allocation   = "testlet",
  factors      = list(glossing = c("none", "marginal_gloss")),
  testlet_size = 4L,
  contrast     = "sum",
  attrition    = 0.03
)

probs3 <- cell_probs_from_diffs(des3, baseline_prob = 0.66, effects_pp = c(glossing = 8))
dgp3 <- calibrate_dgp(
  des3,
  cell_probs     = probs3,
  chance         = 0.25,
  subj_sd = c(0.75, 0.20), item_sd = c(0.50, 0.20),
  corr_structure = 0.10,
  control        = plan_control(stage = "calibration",
    testlet_sd = c(0.45, 0.20),
    participant_testlet_sd = 0.30
  )
)

spec3 <- specify_target(
  dgp3,
  effect         = "glossing",
  scale          = "pp",
  criterion      = "power",
  power_min      = 0.80,
  prob_se_method = "joint_delta",
  engine         = "bayes_laplace"
)

scens3 <- scenario_dgps(
  dgp3,
  effect          = "glossing",
  effect_diffs_pp = c(conservative_6pp = 6, standard_8pp = 8, optimistic_10pp = 10)
)

res3 <- optimize_sample_size(
  spec3,
  n_subj_range      = c(24, 72),
  n_item_range      = c(16, 48),
  scenarios         = scens3,
  standard_scenario = "standard_8pp",
  method            = "grid",
  nsim_final        = 150,
  workers           = 1L,
  seed              = 830303,
  control           = plan_control(stage = "search", nsim_topup = 60L)
)
```

**Figure 3**

*Power Across Passage Designs and Random-Slope Assumptions*

![Passage-nested power and random-slope sensitivity](figures/gallery_03_testlet_robustness.png)

*Note.* The left panel compares the two selected allocations. The right panel uses 200 simulations per slope multiplier at a six-point gain for 72 readers and 48 items.

Under the +8 percentage-point assumption, the search selects 50 readers and 40 items (10 passages). Requiring all three scenarios to pass shifts the candidate to 72 readers and 48 items (12 passages), which cleared the +6 point check in a 60-study top-up (55/60 detections, 97.5% Wilson lower bound 80.1%). However, an independent 200-study check at the nominal slope SD yields 78.5% power (95% Wilson interval 72.3%–83.6%), and scaling the slope SD by 0.70 or 1.35 shifts power between 86.0% and 74.0%. The 72-reader, 48-item allocation should therefore be treated as unconfirmed at +6 points without a larger verification run or additional passages.

## 4. Rasch item calibration {#rasch-calibration}

Sample size requirements for Rasch models depend on whether the study generalizes to newly sampled items (`plan_rasch(bank = "sampled")`) or calibrates one operational item list (`plan_rasch(bank = "fixed")`), and on whether precision is judged by bank-wide root mean squared error (RMSE) or by the worst error across individual items.

```r
# Random-item recovery
des4 <- design_crossed(list(), allocation = "crossed")
dgp4 <- calibrate_dgp(des4, cell_probs = 0.65, chance = 0, subj_sd = 0.85, item_sd = 0.65)

rasch_rand4 <- plan_rasch(bank = "sampled",
  dgp4,
  designs   = expand.grid(n_subj = c(60, 90, 120, 160), n_item = c(16, 24, 36)),
  max_error = c(ability = 0.50, difficulty = 0.30, item_sd = 0.22),
  assurance = 0.80,
  nsim      = 120,
  engine    = "cpp_laplace",
  workers   = 1L,
  seed      = 850501
)

# Fixed 16-item bank with two +/- 3.0 logit anchors
b_bank4 <- c(-3.0, seq(-1.1, 1.1, length.out = 14), 3.0)

bank_mml4 <- plan_rasch(bank = "fixed",
  item_difficulties = b_bank4,
  n_subj            = c(40, 80, 120, 180, 240),
  person_sd         = 0.85,
  max_error         = c(difficulty = 0.45, difficulty_max_abs_error = 0.60),
  method            = "fixed_item",
  engine            = "mml",
  assurance         = 0.80,
  nsim              = 120,
  workers           = 1L,
  seed              = 850502
)
```

**Figure 4**

*Error Targets for Random Items and a Fixed Bank*

![Random-item and fixed-bank Rasch calibration](figures/gallery_04_rasch_calibration.png)

*Note.* Horizontal dashed lines mark 80% attainment. Each allocation uses 120 simulated studies.

In the random-item simulation (left panel), no 16-item design satisfies the joint recovery goal even at 160 examinees (49.2% attainment), because 16 items provide too little information about the population item standard deviation. Increasing the item sample reaches the 80% lower-bound target at $120 \times 24$ (90.8% [84.3%, 94.8%]) and $90 \times 36$ (93.3% [87.4%, 96.6%]).

In the fixed 16-item bank (right panel), bank-wide RMSE $\le 0.45$ logit already passes at 80 examinees (95.8% under fixed-item MML; 100.0% under random-item empirical Bayes). Bounding the largest absolute error across all 16 items at $\le 0.60$ logit requires larger samples: at $N = 40$, 14 of 120 replications yield all-correct or all-incorrect responses on an extreme anchor item (4.2% attainment). Fixed-item MML clears the 80% lower bound at 180 examinees (90.0% [83.3%, 94.2%]), whereas random-item empirical Bayes shrinks the $\pm 3.0$ logit anchors toward the bank mean and requires 240 examinees (93.3% [87.4%, 96.6%]).
