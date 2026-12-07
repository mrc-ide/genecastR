# Presence probability

Two different objects, and the distinction matters. `P(present | X)` is
fully integrated. The quantiles of `P(present | X, theta)` across draws
hold `theta` out, and say how well the data pin a probability rather
than how uncertain the outcome is: presence is a Bernoulli whose
probability is itself uncertain, and the across-draw spread is only part
of the variance.

## Usage

``` r
gc_plot_present(
  pr,
  demes = NULL,
  bands = FALSE,
  highlight = 0.8,
  order = "name",
  ncol = 4L
)
```

## Arguments

- pr:

  A
  [GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

- demes:

  Demes to show; `NULL` for all.

- bands:

  Draw the across-draw quantiles behind the mean. Off by default: they
  say how well the data pin the probability rather than how uncertain
  the outcome is, and three overlapping fills are hard to read at once.

- highlight:

  Shade the stretches where presence exceeds this probability, or `NULL`
  for none. The comparison is against the mean, so a shaded stretch
  reads as "probably present" rather than "confidently probably present"
  – for the stricter reading, pass `bands = TRUE` and look at where the
  lower edge sits.

- order:

  Facet order; see
  [gc_plot_frequency](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md).

- ncol:

  Facet columns.

## Value

A ggplot.
