# Posterior prevalence, smoothed and projected

A functional alias for `fit$project()`. Returns the
[GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md)
itself; its `$curves` element is the one-row-per-site-and-step data
frame that corresponds to the original package's `df_post`.

## Usage

``` r
gc_get_posterior_prev(fit, horizon = 3, ...)
```

## Arguments

- fit:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- horizon:

  Years to project past the last survey.

- ...:

  Passed to `fit$project()`: `n_draws`, `thresholds`, `probs`, `nbins`,
  `n_paths`.

## Value

A
[GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

## See also

[`gc_plot_prev_projection()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_prev_projection.md)
