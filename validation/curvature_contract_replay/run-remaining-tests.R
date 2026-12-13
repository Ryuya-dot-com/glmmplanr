args <- commandArgs(TRUE)
if (!length(args)) stop("Supply an output directory for the test results.")
out <- args[1L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
library(testthat)
x <- parse('tests/testthat/test-core-workflows.R', keep.source=TRUE)
selected <- Filter(function(e) any(grepl('skip_on_cran', deparse(e), fixed=TRUE)), as.list(x))
stopifnot(length(selected) == 2L)
dir.create(file.path(out, "remaining-tests"), showWarnings=FALSE)
writeLines(unlist(lapply(selected, deparse, width.cutoff=120L)),
  file.path(out, "remaining-tests/test-core-remaining.R"))
Sys.setenv(NOT_CRAN='true')
r <- test_dir(file.path(out, "remaining-tests"),
  package='glmmplanr', load_package='installed', reporter='summary')
saveRDS(r, file.path(out, "remaining-results.rds"))
