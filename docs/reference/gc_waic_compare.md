# Compare models by WAIC

Compare models by WAIC

## Usage

``` r
gc_waic_compare(..., n_draws = 500L)
```

## Arguments

- ...:

  Two or more
  [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md)
  objects, ideally named.

- n_draws:

  Posterior draws to use per fit.

## Value

A data frame ordered best first, with `d_waic` against the best model
and `se_diff`, the standard error of **that pairwise difference**
computed from the per-deme contributions. A difference inside one or two
of its own standard errors is not a separation.
