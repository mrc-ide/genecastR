# Corner plot of the shared parameters

The lower triangle of pairwise posteriors, with Pearson correlations.
Use it to tell a genuine ridge – two parameters the data cannot separate
– from one parameter simply absorbing signal from another.

## Usage

``` r
gc_plot_pairs(fit, vars = NULL, n = 2000L)
```

## Arguments

- fit:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- vars:

  Variables to pair. Keep the list short; the panel count is quadratic.
  `NULL`, the default, takes the shared parameters.

- n:

  Draws to plot, thinned evenly.

## Value

A ggplot.
