# From the package root, pass the path to the unmodified OSF trial file.
# This script reads the data only. No study script is sourced.
suppressPackageStartupMessages(library(lme4))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1L, unname(tools::md5sum(args[1])) == "c1edd88f220f15bb575c671edf7d4019")
dat <- read.csv(args[1])
dat$mapping_oneortwo <- factor(dat$mapping_oneortwo, c("one", "two"))
dat$local_global <- factor(dat$local_global, c("global", "local"))
options(contrasts = c("contr.treatment", "contr.poly"))
id <- unique(dat[c("participant", "local_global", "bilingual_monolingual")])
words <- unique(dat[c("Word", "mapping_oneortwo")])
counts <- with(dat, table(participant, Word, block_number))
per_word <- ifelse(words$mapping_oneortwo == "one", 8, 4)
stopifnot(nrow(id) == 80, nrow(words) == 16, sum(per_word == 8) == 4,
          all(sweep(counts[, words$Word, ], 2, per_word, "-") == 0),
          identical(sort(unique(dat$bilingual_monolingual)), 1:2))
print(with(id, table(local_global, bilingual_monolingual)))
print(aggregate(X2nd.Language.Proficency ~ bilingual_monolingual, dat, mean))
training <- subset(dat, block_number <= 3)
print(aggregate(accuracy ~ mapping_oneortwo + local_global, training, mean))
ctrl <- glmerControl(optimizer = "nloptwrap", optCtrl = list(maxfun = 50000), calc.derivs = FALSE)
full <- accuracy ~ block_number + mapping_oneortwo * local_global +
  bilingual_monolingual + (1 | participant) + (1 | Word)
fit_pair <- function(tab, rows) {
  f <- if (tab == "5") update(full, . ~ . - block_number) else full
  both <- glmer(f, data = rows, family = binomial(), control = ctrl)
  main <- update(both, . ~ . - mapping_oneortwo:local_global, data = rows)
  fit <- if (tab == "5") main else both
  lr <- 2 * as.numeric(logLik(both) - logLik(main))
  stopifnot(main@optinfo$conv$opt == 0, both@optinfo$conv$opt == 0,
            !isSingular(main), !isSingular(both))
  vc <- VarCorr(fit)
  b <- fixef(fit)
  data.frame(table = tab, trials = as.integer(nobs(fit)),
             term = c(names(b), "participant", "Word", "interaction_LR"),
             stat = c(rep("OR", length(b)), "variance", "variance", "chi_squared"),
             value = c(exp(b), vc$participant[1], vc$Word[1], lr), row.names = NULL)
}
refits <- rbind(fit_pair("S2", training), fit_pair("4", dat),
                fit_pair("5", subset(dat, block_number == 4)))
print(refits)
reference <- read.csv("inst/extdata/monaghan.csv")
stopifnot(identical(refits[1:4], reference[1:4]),
          all(round(refits$value, ifelse(refits$stat == "chi_squared", 3, 2)) == reference$reported))
print(max(abs(refits$value - reference$refit)))
print(sessionInfo())
