# Observed frequencies, with no model fitted

The survey panel as it stands, before any inference: one point per
survey at its observed frequency `x / n`, with the binomial interval
already stored on the object. Nothing here is a model output, so this is
the plot to look at while deciding whether a fit is worth running, and
the one to show beside
[gc_plot_frequency](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md)
to separate what was measured from what was inferred.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a
[GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md) draws
the observed frequencies.

## Usage

``` r
gc_plot_data(x, demes = NULL, order = "name", ncol = 4L, lines = FALSE)

# S3 method for class 'GCData'
plot(x, ...)
```

## Arguments

- x:

  A [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md).

- demes:

  Demes to show; `NULL` for all.

- order:

  Facet order: `"name"` (the default, alphabetical, or numeric where the
  names are numbers) so a deme keeps the same panel position as in every
  other figure; `"n_nonzero"` to bring the sites carrying most signal
  first; `"first"` to order by earliest non-zero survey. The
  `"p_present"` and `"p_alive"` orders of the fitted plots need
  posterior quantities and are not available here.

- ncol:

  Facet columns.

- lines:

  Join successive surveys within a deme. Off by default: the line is
  interpolation, not an estimate, and reads as one.

- ...:

  Passed to gc_plot_data.

## Value

A ggplot.

A ggplot.

## Details

The intervals are the same `lo`/`hi` columns that
[gc_plot_frequency](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md)
draws on its data points, so the two figures agree on the data even
though only one of them carries a model.

A deme with no non-zero survey is still given a panel. That absence is
information – it is what
[gc_plot_present](https://mrc-ide.github.io/genecastR/reference/gc_plot_present.md)
later puts a probability on – and dropping those panels would hide it.

## Examples

``` r
# \donttest{
d <- gc_example_data(M = 16)
#> 16 row(s) with n == 0 dropped (no information).
gc_plot_data(d)

gc_plot_data(d, order = "first")

# }
```
