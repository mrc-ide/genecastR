# Latent frequency with predictive bands

The bands are **unconditional**: the atom at zero carries
`1 - p_present`, so a band resting on zero means absence is the likelier
state rather than a frequency near zero. They are predictive – the
parameters, the latent path and the Wright-Fisher noise are all
integrated out.

## Usage

``` r
gc_plot_frequency(
  pr,
  demes = NULL,
  inner = TRUE,
  present = FALSE,
  order = "name",
  ncol = 4L
)

# S3 method for class 'GCProjection'
plot(x, ...)
```

## Arguments

- pr:

  A
  [GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

- demes:

  Demes to show; `NULL` for all.

- inner:

  Also draw the inner band, when those quantiles were computed.

- present:

  Overlay `P(present | X)` as a dashed line. Off by default: it shares
  an axis with the frequency without sharing its meaning, which is easy
  to misread.
  [`gc_plot_present()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_present.md)
  draws it on its own, with the across-draw quantiles.

- order:

  Facet order: `"name"` (the default, alphabetical, or numeric where the
  names are numbers) so that a deme keeps the same panel position across
  every figure; `"p_present"` or `"p_alive"` to sort by the quantity
  instead.

- ncol:

  Facet columns.

- x:

  A
  [GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

- ...:

  Passed to gc_plot_frequency.

## Value

A ggplot.

## Functions

- `plot(GCProjection)`: Default plot for a projection.
