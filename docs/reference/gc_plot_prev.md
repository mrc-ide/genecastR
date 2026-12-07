# Observed prevalence, with no model fitted

A functional alias for
[`gc_plot_data()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_data.md),
matching the original package's `plot_prev()`. Pass `demes` to show a
single site.

## Usage

``` r
gc_plot_prev(x, demes = NULL, ...)
```

## Arguments

- x:

  A [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md),
  or a [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md)
  whose data is used.

- demes:

  Sites to show; `NULL` for all.

- ...:

  Passed to
  [`gc_plot_data()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_data.md):
  `order`, `ncol`, `lines`.

## Value

A ggplot.

## See also

[`gc_plot_prev_projection()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_prev_projection.md)
for the same plot with the fitted and projected frequency over it.

## Examples

``` r
# \donttest{
d <- gc_example_data(M = 16)
#> 16 row(s) with n == 0 dropped (no information).
gc_plot_prev(d, demes = "Agago")

# }
```
