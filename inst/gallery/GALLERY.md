# `glmmplanr` Visual Recipe Gallery

An end-to-end showcase of **four domain-specific sample size and precision planning workflows** for crossed binary Generalized Linear Mixed Models (GLMMs) and Explanatory Item Response Models:

- **Interactive Browser Gallery**: Explore online at <https://ryuya-dot-com.github.io/glmmplanr/> or open [`index.html`](index.html) locally (`browseURL(system.file("gallery", "index.html", package = "glmmplanr"))`) to compare sample size combinations, explore trade-offs, and see the R code and example sample size justifications.
- **Using the examples**. Figures 1 and 3 show saved results from an earlier calculation. The accompanying code uses the current estimator and decision rules, so numerical results can differ. Run `Rscript --vanilla inst/gallery/build_gallery.R` from a source checkout to generate new figures and simulation data. Use a separate checkout to keep the original figures.


---

## Quick Recipe Navigator

| # | Research Domain | Core Design & Statistical Challenge | Key `glmmplanr` Functions | Design illustrated |
|---|---|---|---|---|
| [1](#recipe-1-psycholinguistics--balanced-2x2-latin-square-3afc-experiment) | **Psycholinguistics** | Counterbalanced $2 \times 2$ Latin-square, 3AFC guessing floor ($g = 1/3$), separate targets for power $\ge 80\%$ and 95% CI width $\le 12\text{ pp}$ | `design_crossed()`, `cell_probs_from_diffs()`, `calibrate_dgp()`, `specify_target()`, `optimize_sample_size()`, `switch_preference()` | **44 subjects $\times$ 32 items** (Power 91.1%, Mean CI 11.06 pp) |
| [2](#recipe-2-behavioral-experiments--between-subject-incomplete-block--scale-calibration) | **Behavioral Experiments** | Two-arm intervention, 50% incomplete-block item sampling (16 of 32 items/participant), dropout + attrition, logistic non-collapsibility | `design_crossed(items_per_subject = 16)`, `check_dgp()`, `validate_design_point()` | **96 subjects $\times$ 32-item bank** (power 75.7%, lower bound 68.0%, 80% target unresolved) |
| [3](#recipe-3-reading-comprehension--explanatory-irt--testlet-nested-passages--multi-scenario-robustness) | **Reading & Explanatory IRT** | 4 comprehension items nested per passage (`testlet`), 4AFC ($g = 0.25$), reader-by-passage local dependence, 6 / 8 / 10 pp multi-scenario robustness | `design_testlet()`, `scenario_dgps()`, `report_plan()` | Standard (8 pp): **52 $\times$ 32**<br>All-scenario robust: **70 $\times$ 40** (`+18` subj, `+8` items) |
| [4](#recipe-4-psychometrics--language-assessment--random-item-vs-fixed-item-bank-rasch-calibration) | **Psychometrics & Assessment** | Random-item generalization vs. calibrating a fixed 16-item anchor bank containing extreme $\pm 3.0$ logit items | `plan_rasch_precision()`, `plan_rasch_fixed_bank()` | Random-item: **120 $\times$ 24** or **90 $\times$ 36**<br>Fixed bank (all 16 items $\le 0.60$): **180 examinees** (MML) |

---

<a id="recipe-1-psycholinguistics--balanced-2x2-latin-square-3afc-experiment"></a>

## Recipe 1: Psycholinguistics — Balanced $2 \times 2$ Latin-Square 3AFC Experiment

### Design and Analysis Goals
This vocabulary-learning study crosses incidental versus intentional learning with massed versus distributed spacing across four counterbalanced Latin-square lists. Each response is scored as correct or incorrect, with a guessing floor of $1/3$ for three choices. The design must provide enough power to detect the accuracy difference and enough precision to estimate its size.

### Complete R Workflow

```r
library(glmmplanr)

# 1. Declare a 2x2 counterbalanced Latin-square design (enforces multiples of 4 x 4)
des1 <- design_crossed(
  factors = list(
    exposure = c("incidental", "intentional"),
    spacing  = c("massed", "distributed")
  ),
  allocation = "latin_square",
  contrast   = "sum",
  attrition  = 0.05
)

# 2. Specify substantive marginal percentage-point effects & invert 3AFC (g = 1/3) DGP
probs1 <- cell_probs_from_diffs(
  des1,
  baseline_prob = 0.64,
  effects_pp    = c(exposure = 9, spacing = 5, "exposure:spacing" = 3)
)
dgp1 <- calibrate_dgp(
  des1,
  cell_probs      = probs1,
  chance          = 1 / 3,
  subj_sd = c(prob_range_to_sd(c(0.45, 0.84), chance = 1 / 3), rep(0.25, 3L)),
  item_sd = c(prob_range_to_sd(c(0.46, 0.85), chance = 1 / 3), rep(0.25, 3L)),
  corr_structure  = 0.15
)

# 3. Target both >= 80% power AND 95% CI width <= 12 pp on the marginal pp scale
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

# 4. Optimize across (N_subj x N_item) and extract the verified Pareto frontier
res1 <- optimize_sample_size(
  spec1,
  n_subj_range = c(24, 80),
  n_item_range = c(16, 48),
  prefer       = "balanced",
  method       = "grid",
  nsim_final   = 180,
  workers      = 1L,
  seed         = 810101,
  control      = optimize_control(nsim_topup = 80L)
)

plot(res1, type = "contour")
plot(res1, type = "pareto")
```

### Visual Output & Interpretation

**Figure 1**

*Power, Interval Width and Participant–Item Allocations in a Three-Choice Study*

![Saved results for the vocabulary study and non-dominated designs](figures/gallery_01_latin_square_3afc.png)

*Note.* In the saved simulation, 48 participants and 20 items gave estimated power of 81.1%, but only 1.1% of intervals met the 12-point width limit. A point estimate above 80% alone does not establish a pass. The current code displays separate panels for power and width attainment and uses 97.5% Wilson intervals for each of two planned looks.

Among the seven non-dominated designs in the saved grid, 44 participants with 32 items and 32 participants with 44 items both require 1,408 trials. The fewest-trials rule selects 44 participants and 32 items after breaking the tie using the balance of the two counts. Prioritizing fewer participants selects 32 participants and 44 items.


---

<a id="recipe-2-behavioral-experiments--between-subject-incomplete-block--scale-calibration"></a>

## Recipe 2: Behavioral Experiments — Between-Subject Incomplete-Block & Scale Calibration

### Why Generic Simulators Struggle Here
When random intercepts are substantial ($\text{SD}_{\text{subj}} = 1.05$, $\text{SD}_{\text{item}} = 0.80$), **logistic non-collapsibility** pulls population-averaged (marginal) probabilities toward $50\%$. Plugging `qlogis(c(0.60, 0.72))` directly into a GLMM simulator (`beta = 0.539`) silently shrinks the true population-averaged treatment effect from **+12.0 pp down to +9.5 pp**, distorting sample size calculations before a single dataset is simulated. In addition, participants often complete only a **random subset of an item bank** (`items_per_subject = 16` of `32` items) with both participant dropout (`4%`) and trial missingness (`5%`).

### Complete R Workflow

```r
# 1. Two-arm between-subject design with 50% incomplete-block presentation & dropout
des2 <- design_crossed(
  factors             = list(arm = c("control", "intervention")),
  allocation          = "between_subj",
  between_subj        = "arm",
  contrast            = "treatment",
  items_per_subject   = 16L,   # Each participant sees 16 items drawn from a 32-item bank
  attrition           = 0.05,  # 5% random trial missingness
  participant_dropout = 0.04,  # 4% whole-participant dropout
  item_seed           = 402L
)

# 2. Invert marginal 60% vs. 72% (+12 pp) under crossed random intercepts
dgp2 <- calibrate_dgp(
  des2,
  cell_probs     = c(control = 0.60, intervention = 0.72),
  chance         = 0,
  subj_sd        = 1.05,
  item_sd        = 0.80,
  slope_sd_ratio = 0,
  corr_structure = 0
)
check_dgp(dgp2, plot = FALSE)$cell_diagnostics

# 3. Pre-registration validation under paired H0 (0 pp) and H1 (+12 pp)
spec2 <- specify_target(
  dgp2, effect = "arm", scale = "pp",
  criterion = "power", power_min = 0.80, prob_se_method = "joint_delta",
  engine = "bayes_laplace"
)
validate_design_point(spec2, n_subj = 96, n_item = 32, nsim = 140, seed = 820030)
```

### Visual Output & Interpretation

**Figure 2**

*Marginal and Conditional Probabilities and Operating Characteristics Under Partial Presentation*

![Marginal and conditional probabilities alongside power, coverage and Type I error for 48 to 120 participants](figures/gallery_02_incomplete_block_dgp.png)

*Note.* The right panel shows 95% Wilson intervals for 140 studies per condition at each sample size. Reference lines mark 5%, 80% and 95%. Each participant was assigned 16 of 32 items.

- **Left panel.** To achieve a true marginal **60.0% vs. 72.0%** (+12.0 pp) effect across future participants and items, `calibrate_dgp()` solves for conditional $\beta = 0.708$ (corresponding to $63.2\%$ vs. $77.7\%$ at $\mathbf{u} = \mathbf{0}$). Naive logit transformation ($\beta = 0.539$) yields only $57.5\%$ vs. $67.1\%$ (+9.5 pp).
- **Right panel.** At 96 recruits, 106 of 140 studies detected the 12-point effect (75.7%, 95% Wilson interval 68.0% to 82.1%). The interval spans the 80% target. Planned coverage was 93.6%. Under the null, 6 of 140 studies detected a difference (4.3%). At 120 recruits, 14 of 140 null studies detected a difference. Check false positives separately before choosing a design.

---

<a id="recipe-3-reading-comprehension--explanatory-irt--testlet-nested-passages--multi-scenario-robustness"></a>

## Recipe 3: Reading Comprehension & Explanatory IRT — Testlet-Nested Passages & Multi-Scenario Robustness

### Why Generic Simulators Struggle Here
In reading comprehension, listening assessment, and vignette experiments, multiple items share a common stimulus passage (**testlet structure**, Wang & Wilson, 2005). Ignoring passage-level clustering and reader-by-passage local dependence (`participant_testlet_sd`) understates standard errors. Furthermore, when true effect sizes are uncertain (e.g., marginal glossing may improve 4AFC comprehension by **+6, +8, or +10 pp**), researchers need the exact **sample-size increment** required to protect against conservative scenarios.

### Complete R Workflow

```r
# 1. Testlet design: 4 comprehension items nested per reading passage (4AFC, g = 0.25)
des3 <- design_testlet(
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
  subj_sd        = c(0.75, 0.20),
  item_sd        = c(0.50, 0.20),
  corr_structure = 0.10,
  control        = calibrate_control(
    testlet_sd             = c(0.45, 0.20),
    participant_testlet_sd = 0.30 # Reader-by-passage local dependence stress test
  )
)

# 2. Multi-scenario robustness across +6 pp, +8 pp (standard), and +10 pp
spec3 <- specify_target(
  dgp3, effect = "glossing", scale = "pp", criterion = "power",
  power_min = 0.80, prob_se_method = "joint_delta", engine = "bayes_laplace"
)
scens3 <- scenario_dgps(
  dgp3, effect = "glossing",
  effect_diffs_pp = c(conservative_6pp = 6, standard_8pp = 8, optimistic_10pp = 10)
)

res3 <- optimize_sample_size(
  spec3,
  n_subj_range      = c(24, 72),
  n_item_range      = c(16, 48), # Automatically snapped to balanced passage multiples (8 items = 2 passages)
  scenarios         = scens3,
  standard_scenario = "standard_8pp",
  method            = "grid",
  nsim_final        = 150,
  workers           = 1L,
  seed              = 830303,
  control           = optimize_control(nsim_topup = 60L)
)

report_plan(res3)
```

### Visual Output & Interpretation

**Figure 3**

*Detection Across Passage Designs and Random-Slope Assumptions*

![Saved testlet simulation and random-slope sensitivity](figures/gallery_03_testlet_robustness.png)

*Note.* In this earlier simulation, the standard scenario selected 52 readers and 32 items. Requiring a pass across the three scenarios selected 70 readers and 40 items. At this allocation under the six-point contrast, multiplying the random-slope SDs by 1.35 gave estimated power of 75.5%. Check all assumptions relevant to the planned study.


---

<a id="recipe-4-psychometrics--language-assessment--random-item-vs-fixed-item-bank-rasch-calibration"></a>

## Recipe 4: Psychometrics & Language Assessment — Random-Item vs. Fixed-Item-Bank Rasch Calibration

### Why Generic Simulators Struggle Here
Psychometric sample size planning depends critically on **which items you generalize to** and **whether accuracy is defined on average or per item**:
1. **Random-Item Rasch (`plan_rasch_precision()`)**: Both examinees and items are sampled anew in each replication; precision requires recovering ability, item difficulties, *and* the population item SD ($\sigma_{\text{item}}$).
2. **Fixed-Item-Bank Calibration (`plan_rasch_fixed_bank()`)**: The same 16 operational anchor items — including two extreme items at $\pm 3.0\text{ logits}$ — are calibrated repeatedly. Bank-wide RMSE can look excellent while extreme anchor items suffer zero-correct trials or shrinkage bias!

### Complete R Workflow

```r
# Part A: Random-item Rasch precision (generalizing to new examinees & new items)
des4 <- design_crossed(list(), allocation = "crossed")
dgp4 <- calibrate_dgp(des4, cell_probs = 0.65, chance = 0, subj_sd = 0.85, item_sd = 0.65)

rasch_rand4 <- plan_rasch_precision(
  dgp4,
  designs   = expand.grid(n_subj = c(60, 90, 120, 160), n_item = c(16, 24, 36)),
  max_error = c(ability = 0.50, difficulty = 0.30, item_sd = 0.22),
  assurance = 0.80,
  nsim      = 120,
  engine    = "cpp_laplace",
  workers   = 1L,
  seed      = 850501
)

# Part B: Fixed 16-item bank with two +/-3.0 logit anchors (MML vs. Random-Item EB)
b_bank4 <- c(-3.0, seq(-1.1, 1.1, length.out = 14), 3.0)

bank_mml4 <- plan_rasch_fixed_bank(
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
subset(as.data.frame(bank_mml4), target == "joint")
plot(bank_mml4, type = "items", metric = "bias")
report_plan(bank_mml4)
```

### Visual Output & Interpretation

**Figure 4**

*Precision for Random Items and a Fixed Bank*

![Joint attainment for random items and separate error targets for a fixed bank](figures/gallery_04_rasch_calibration.png)

*Note.* The random-item example tested 16, 24 and 36 items. At 160 examinees, 48.3% of simulated studies with 16 items met all three error limits together. With 24 items, the design passed at 120 examinees. Counts between 16 and 24 were not evaluated.

- **Panel B (Fixed 16-Item Bank with $\pm 3.0$ Logit Anchors)**:
  - **Bank-wide RMSE $\le 0.45$** (solid lines) passes already at **80 examinees** (`95.8%` Fixed-Item MML; `100.0%` Random-Item EB).
  - **Worst-item max absolute error $\le 0.60$ across all 16 items** (dashed lines) is far stricter: at $N = 40$, $14/120$ replications produce all-correct or all-incorrect extreme anchor items (`4.2%` attainment). Fixed-Item MML passes at **180 examinees** (`90.0% [83.3%, 94.2%]`), whereas Random-Item Empirical Bayes pulls the $\pm 3.0\text{ logit}$ anchors toward the bank mean and requires **240 examinees** (`90.8%`) to clear the 80% Wilson lower bound.
