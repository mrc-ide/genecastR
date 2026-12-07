# Build a survey panel

A functional alias for `GCData$new()`, so a script can be written
entirely in functions. The panel is the same
[GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md) either
way, and
[`gc_example_data()`](https://mrc-ide.github.io/genecastR/reference/gc_example_data.md)
returns one built this way from the shipped data.

## Usage

``` r
gc_data(
  surveys,
  M = 16,
  cols = c(deme = "deme", time = "time", x = "x", n = "n"),
  ...
)
```

## Arguments

- surveys:

  A data frame, one row per survey.

- M:

  Lattice steps per unit time. The published fits use 16.

- cols:

  Named character vector mapping the four required fields (`deme`,
  `time`, `x`, `n`) onto columns of `surveys`.

- ...:

  Passed to `GCData$new()`: `t0`, `snap`, `on_collision` and `quiet`.
  `t0` rarely needs setting, since
  [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md)
  anchors the window on `intro_t_min` when it fits.

## Value

A [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md).

## See also

[`gc_run_mcmc()`](https://mrc-ide.github.io/genecastR/reference/gc_run_mcmc.md),
[`gc_plot_prev()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_prev.md),
[`gc_get_CIs()`](https://mrc-ide.github.io/genecastR/reference/gc_get_CIs.md)

## Examples

``` r
gc_data(data.frame(district   = rep(c("a", "b"), each = 3),
                   year       = rep(2016:2018, 2),
                   n_positive = c(0L, 1L, 3L, 0L, 0L, 1L),
                   n_tested   = rep(30L, 6)),
        M = 4,
        cols = c(deme = "district", time = "year",
                 x = "n_positive", n = "n_tested"))
#> <GCData>
#>   demes    : 2 (a, b)
#>   surveys  : 6 (3 non-zero)
#>   window   : 2015 to 2018   M = 4, T = 12 steps
```
