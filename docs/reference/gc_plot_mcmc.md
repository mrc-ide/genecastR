# Posterior scatter and density over the fitted parameters

Functional aliases for
[`gc_plot_pairs()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_pairs.md)
and
[`gc_plot_hist()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_hist.md),
matching the original package's `plot_mcmc_scatter()` and
`plot_mcmc_density()`.

## Usage

``` r
gc_plot_mcmc_scatter(fit, ...)

gc_plot_mcmc_density(fit, ...)
```

## Arguments

- fit:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- ...:

  Passed to the underlying plot: `vars` and `n` for the scatter, `vars`,
  `bins`, `alpha`, `linewidth` and `ncol` for the density.

## Value

A ggplot.

## Examples

``` r
# \donttest{
fit <- gc_example_fit()$fit
gc_plot_mcmc_density(fit, vars = "S")

# }
```
