# Introduction and establishment times

`t*` is the founding event. `T_est` is the start of the excursion that
produced the first detected count: walk back from the first survey with
a non-zero count until the deme is empty. Both integrate to one in a
deme that was detected; `T_est` is absent in one that was not, there
being no observed lineage to date. `T_est` lies between `t*` and the
first detection, and the gap from `t*` is the time the lineage spent
undetected – or the span over which an earlier arrival died out.

## Usage

``` r
gc_plot_times(
  pr,
  type = c("cdf", "pmf"),
  which = c("both", "tfirst", "test"),
  demes = NULL,
  order = "name",
  ncol = 4L
)
```

## Arguments

- pr:

  A
  [GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

- type:

  `"cdf"` or `"pmf"`. Densities are per unit time, so the two quantities
  are on one scale whatever the lattice resolution.

- which:

  Which times to draw.

- demes:

  Demes to show; `NULL` for all.

- order:

  Facet order; see
  [gc_plot_frequency](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md).

- ncol:

  Facet columns.

## Value

A ggplot.
