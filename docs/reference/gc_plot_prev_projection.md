# Fitted and projected prevalence over the observed surveys

A functional alias for
[`gc_plot_frequency()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md),
matching the original package's `plot_prev(df_post = , df_data = )`. The
surveys are drawn as points with intervals and the model's smoothed and
projected frequency over them.

## Usage

``` r
gc_plot_prev_projection(x, horizon = 3, demes = NULL, ...)
```

## Arguments

- x:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md) or a
  [GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

- horizon:

  Years to project past the last survey. Only when `x` is a
  [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- demes:

  Sites to show; `NULL` for all.

- ...:

  Passed to
  [`gc_plot_frequency()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md):
  `inner`, `present`, `order`, `ncol`.

## Value

A ggplot.

## Details

Accepts either a
[GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md), in
which case the projection is computed (and cached on the fit, so
repeating the call is free), or a
[GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md)
already in hand. `horizon` applies only in the first case; passing it
with a projection is an error rather than a silent no-op, since it would
otherwise look as though the horizon had changed.

## Examples

``` r
# \donttest{
fit <- gc_example_fit()$fit
gc_plot_prev_projection(fit, horizon = 3, demes = "Agago")

# }
```
