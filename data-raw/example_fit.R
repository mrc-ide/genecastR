## The single example fit every tutorial is built on.
##
## Regenerate with:
##
##   Rscript data-raw/example_fit.R
##
## This writes into the SOURCE tree.  `gc_example_fit()` reads through
## system.file(), which resolves to the installed library, so reinstall
## afterwards or you will keep testing the old object:
##
##   R CMD INSTALL .
##
## R6 objects serialise their methods, so ANY change to a GCFit or
## GCProjection method also needs this re-run before the stored fit shows
## the new behaviour.  That is why the tutorials prefer the functional
## interface (gc_estimate_Bayesian() and friends), which is resolved from
## the installed package at call time and so cannot go stale this way.
##
## Reproducible: `cores` changes nothing, because each chain is seeded
## inside its own worker.
library(genecastR)

## The window is derived from the arrival prior: asking for arrival from
## 2010 anchors step 1 on 2010, six years before the first survey.
d <- gc_example_data(M = 16)

## The arrival prior is REQUIRED and stated here rather than defaulted:
## the variant could have arrived any time from 2010, with a mean of 2020.
ctl <- gc_control(intro_t_min = 2010, intro_t_mean = 2020,
                  intro_t_learn = "shape", intro_t_shape = 2)

el <- system.time(
  fit <- GCFit$new(d, chains = 4, iter = 4000, warmup = 2000, seed = 101,
                   cores = 4, control = ctl)
)

## `n_paths` is what makes T_est and the joint available, so the
## introduction-time tutorial needs it.
set.seed(17)
pr <- fit$project(horizon = 3, n_draws = 400, n_paths = 400,
                  thresholds = c(0.01, 0.05, 0.10))

print(fit)
cat(sprintf("fit wall-clock: %.0f s on 4 cores\n", el[["elapsed"]]))
saveRDS(list(fit = fit, pr = pr), "inst/extdata/example_fit.rds",
        compress = "xz")
