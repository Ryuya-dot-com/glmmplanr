args <- commandArgs(TRUE)
if (!length(args)) stop("Supply an output directory for the test results.")
out <- args[1L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
files <- list.files('tests/testthat', '^test-.*[.]R$')
groups <- sub('[.]R$', '', sub('^test-', '', files))
remaining <- setdiff(groups, c('laplace-status', 'laplace-covariance'))
stopifnot(length(remaining) == length(files)-2L)
cat('Installed version:', as.character(packageVersion('glmmplanr')), '\n')
print(sessionInfo())
r <- testthat::test_dir('tests/testthat', filter = paste(remaining, collapse = '|'),
  package = 'glmmplanr', load_package = 'installed', reporter = 'summary')
saveRDS(r, file.path(out, "regression-results.rds"))
