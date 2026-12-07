# Trace plots for the shared parameters

Trace plots for the shared parameters

## Usage

``` r
gc_plot_trace(fit, vars = NULL, ncol = 2L)

# S3 method for class 'GCFit'
plot(x, ...)
```

## Arguments

- fit:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- vars:

  Variables to show. A bare stem such as `"N_eff"` stands for every
  indexed variable with that name. `NULL`, the default, takes the shared
  parameters, naming the panel-level size as the fitted structure does.

- ncol:

  Facet columns.

- x:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- ...:

  Passed to gc_plot_trace.

## Value

A ggplot.

## Functions

- `plot(GCFit)`: Default plot for a fit.
