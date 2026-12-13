test_that("complementary pairs balance positions and all transitions before loss", {
  f <- list(method = c("restudy", "retrieval"))
  d <- design_crossed(f, order_seed = 2026, transition_balance = TRUE, block_size = 8)
  expect_true(d$position_balance)
  set.seed(38)
  old <- .Random.seed
  s <- generate_design_schedule(d, 48, 24)
  expect_identical(old, .Random.seed)
  expect_identical(s, generate_design_schedule(d, 48, 24))
  counts <- check_order(s)
  expect_true(all(counts$position == 24L))
  expect_true(all(counts$transitions == 276L))
  expect_true(all(counts$starts == 24L))
  expect_equal(sum(check_order(s, TRUE)$transitions), 48 * 21)
  assignment <- function(tr) sort(paste(tr$subj_id, tr$list_id, tr$item_id, tr$cell_id))
  reference <- generate_design_schedule(design_crossed(f), 48, 24)
  expect_identical(assignment(s$trials), assignment(reference$trials))
  d$order_seed <- 2027L
  other <- generate_design_schedule(d, 48, 24)
  expect_false(identical(s$trials$item_id, other$trials$item_id))
  expect_true(all(check_order(other)$transitions == 276L))
  stimuli <- expand.grid(item_id = 1:24, cell_id = 1:2)
  stimuli$stimulus <- paste("item", stimuli$item_id)
  manifest <- export_schedule(s, stimuli, "psychopy", tempfile())
  expect_true(all(manifest$transition_balance))
})

test_that("mixed groups and every complete cohort meet the transition and run bounds", {
  for (cap in list(NULL, 2L, 3L, 5L)) {
    d <- design_crossed(list(task = c("A","B"), group = c("X","Y","Z")),
      between_subj = "group", transition_balance = TRUE, order_seed = 72, max_run = cap)
    expect_equal(d$k_subj, 12L)
    for (m in seq(4, 24, by = d$k_item)) {
      tr <- generate_design_schedule(d, 24, m)$trials
      people <- split(as.character(tr$task), tr$subj_id)
      if (!is.null(cap))
        expect_true(all(vapply(people, function(p) max(rle(p)$lengths) <= cap, TRUE)))
      # Count adjacent labels independently from check_order().
      by_group <- split(tr, list(tr$group, (tr$subj_id - 1L) %/% 12L))
      expect_true(all(vapply(by_group, function(a) {
        pairs <- unlist(lapply(split(as.character(a$task), a$subj_id), function(z)
          paste(z[-length(z)], z[-1L])))
        all(table(a$task, a$trial_position) == 2L) &&
          length(unique(pairs)) == 4L && all(table(pairs) == m - 1L)
      }, TRUE)))
    }
  }
})

test_that("unsupported constraints fail early and balanced looks retain their prefix", {
  f <- list(task = c("A","B"))
  make <- function(...) design_crossed(f, order_seed = 17, transition_balance = TRUE, ...)
  expect_error(design_crossed(f, transition_balance = NA), "transition_balance")
  expect_error(design_crossed(f, transition_balance = TRUE), "order_seed")
  expect_error(make(max_run = 1), "repetitions")
  expect_error(make(items_per_subject = 8), "full lists")
  for (type in c("between_subj", "between_item", "crossed", "testlet"))
    expect_error(make(allocation = type), "two complementary")
  expect_error(design_crossed(list(task = letters[1:3]), order_seed = 3,
                              transition_balance = TRUE), "two complementary")
  expect_error(generate_design_schedule(make(), 8, 2), "four items")
  expect_error(generate_design_schedule(make(), 6, 12), "multiple")
  expect_error(generate_design_schedule(make(max_run = 2), 8, 10), "multiple")
  d <- make()
  g <- calibrate_dgp(d, c(.5,.6), subj_sd = .5, item_sd = .4)
  sp <- specify_target(g, "task", "logit")
  expect_error(evaluate_sequential_design(sp, c(8,16), c(6,12), nsim = 2), "fixed item bank")
  p <- evaluate_sequential_design(sp, c(8,16), 10, nsim = 2)
  first <- generate_design_schedule(d, 8, 10)$trials
  expect_identical(p$schedule$trials$item_id[1:80], first$item_id)
  expect_match(report_plan(p, FALSE), "first-order transitions")
  expect_error(optimize_sample_size(sp, 8, 2, method = "grid", workers = 1), "four items")
  plan <- optimize_sample_size(sp, 8, c(2,6), method = "grid", workers = 1,
    nsim_final = 4, verbose = FALSE, control = optimize_control(nsim_sensitivity = 0L))
  expect_equal(sort(unique(as.data.frame(plan)$n_item)), c(4,6))
  expect_match(report_plan(plan, FALSE), "first-order transitions")
  v <- validate_design_point(sp, 8, 10, nsim = 4)
  expect_match(report_plan(v, FALSE), "first-order transitions")
  old <- g
  old$design$transition_balance <- NULL
  expect_false(dgp_is_equivalent(old, g))
  old$design$transition_balance <- FALSE
  legacy <- old
  legacy$design$transition_balance <- NULL
  expect_true(dgp_is_equivalent(legacy, old))
  expect_true(dgp_is_equivalent(old, legacy))
})
