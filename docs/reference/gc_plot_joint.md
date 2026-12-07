# Joint posterior of the two introduction times

Every sampled path carries both times, so the pairing costs nothing.
Mass lies on and above the diagonal only: the excursion alive at `T`
cannot begin before the variant first appears. On the diagonal means the
lineage that was detected is the one that originally arrived; above it
means the first arrival died out and a later one founded what was
eventually seen. Neither marginal can distinguish the two.

## Usage

``` r
gc_plot_joint(pr, demes = NULL, ncol = 4L)
```

## Arguments

- pr:

  A
  [GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md)
  built with `n_paths > 0`.

- demes:

  Demes to show; `NULL` for all.

- ncol:

  Facet columns.

## Value

A ggplot.
