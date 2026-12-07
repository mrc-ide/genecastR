# Fit the model

A functional alias for `GCFit$new()`, for code written in the style of
the original genecastR. The fitted object is the same
[GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md) either
way.

## Usage

``` r
gc_run_mcmc(data, ...)
```

## Arguments

- data:

  A [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md),
  from
  [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md)`$new()`
  or
  [`gc_example_data()`](https://mrc-ide.github.io/genecastR/reference/gc_example_data.md).

- ...:

  Passed to `GCFit$new()`: `chains`, `iter`, `warmup`, `seed`,
  `control`, `cores`, `progress`, `quiet`.

## Value

A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

## Details

Note that `iter` is the total chain length and `warmup` the part
discarded, so the original package's `burnin = 100, samples = 1000` is
`warmup = 100, iter = 1100` here.

## See also

[`gc_get_posterior_prev()`](https://mrc-ide.github.io/genecastR/reference/gc_get_posterior_prev.md),
[`gc_estimate_Bayesian()`](https://mrc-ide.github.io/genecastR/reference/gc_estimate_Bayesian.md)

## Examples

``` r
# \donttest{
d <- gc_example_data(M = 16)
#> 16 row(s) with n == 0 dropped (no information).
fit <- gc_run_mcmc(d, chains = 2, iter = 400, warmup = 200)
#> Error: `intro_t_min` is required: a fit must state when the variant could have arrived.
#> Pass one value for the whole panel, e.g. gc_control(intro_t_min = 2010, intro_t_mean = 2020), or a vector naming every deme.
# }
```
