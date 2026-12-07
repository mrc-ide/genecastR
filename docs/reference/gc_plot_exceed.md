# Exceedance probability

Exceedance probability

## Usage

``` r
gc_plot_exceed(pr, thresholds = NULL, demes = NULL, order = "name", ncol = 4L)
```

## Arguments

- pr:

  A
  [GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

- thresholds:

  Thresholds to draw; defaults to all that were computed.

- demes:

  Demes to show; `NULL` for all.

- order:

  Facet order; see
  [gc_plot_frequency](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md).

- ncol:

  Facet columns.

## Value

A ggplot.
