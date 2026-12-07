# Posterior histograms, by chain

One panel per variable, with the chains drawn separately rather than
shared. Chains that disagree show up here as displaced humps, which a
shared histogram hides and a trace plot can make hard to judge.

## Usage

``` r
gc_plot_hist(
  fit,
  vars = NULL,
  bins = 35L,
  alpha = 0.1,
  linewidth = 0.8,
  ncol = 2L
)
```

## Arguments

- fit:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- vars:

  Variables to show. A bare stem such as `"N_eff"` stands for every
  indexed variable with that name. `NULL`, the default, takes the shared
  parameters, naming the panel-level size as the fitted structure does.

- bins:

  Histogram bins.

- alpha:

  Opacity of the bars. Kept low on purpose: four overlapping fills
  cannot encode chain identity at any opacity, so the outline does that
  work and the fill only marks where the mass is.

- linewidth:

  Width of the step outline.

- ncol:

  Facet columns.

## Value

A ggplot.
