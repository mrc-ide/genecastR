# Credible intervals on the fitted parameters

A functional alias in the style of the original package's
`estimate_Bayesian()`, which reported quantiles of the selection
coefficient. Here any parameter may be asked for, and the default is the
growth advantage `S`.

## Usage

``` r
gc_estimate_Bayesian(fit, vars = "S", probs = c(0.025, 0.5, 0.975))
```

## Arguments

- fit:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- vars:

  Parameters to report. The default is `"S"`; `NULL` gives everything
  `fit$summary()` reports.

- probs:

  Quantiles to return.

## Value

A data frame, one row per parameter, with a column per quantile named in
the original package's style (`Q2.5`, `Q50`, `Q97.5`).

## Examples

``` r
gc_estimate_Bayesian(gc_example_fit()$fit)
#>   variable       Q2.5       Q50     Q97.5
#> 1        S -0.1706361 0.1995227 0.5734821
```
