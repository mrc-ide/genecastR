# Binomial intervals on the observed prevalence

A functional alias in the style of the original package's `get_CIs()`.
Intervals are Jeffreys (beta) intervals, which behave sensibly when a
survey returns no positives.

## Usage

``` r
gc_get_CIs(x, level = 0.95)
```

## Arguments

- x:

  A [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md),
  or a [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md)
  whose data is used.

- level:

  Interval level.

## Value

A data frame of the surveys with `f`, `lo` and `hi` columns.

## Details

At the default `level`, this reproduces the `lo` and `hi` columns
carried on `data$surveys` and the interval
[`gc_plot_prev()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_prev.md)
draws. Both are 95%.

## Examples

``` r
head(gc_get_CIs(gc_example_data(M = 16)))
#> 16 row(s) with n == 0 dropped (no information).
#>    deme time  x  n          f          lo         hi
#> 1 Agago 2016  0 30 0.00000000 0.000000000 0.07967817
#> 2 Agago 2017  2 44 0.04545455 0.009564606 0.13791534
#> 3 Agago 2018  1 31 0.03225806 0.003502918 0.14103799
#> 4 Agago 2019 10 47 0.21276596 0.114978560 0.34467225
#> 5 Agago 2020 33 79 0.41772152 0.313538187 0.52781154
#> 6 Agago 2021  8 50 0.16000000 0.078667484 0.27932633
```
