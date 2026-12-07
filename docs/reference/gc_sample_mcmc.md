# Draw a sample of posterior parameter values

A functional alias in the style of the original package's
`sample_mcmc()`, which returned a set of draws to feed forward into
prediction. Here the projection marginalises over the posterior for you,
so this is mainly for bespoke downstream calculations.

## Usage

``` r
gc_sample_mcmc(fit, n_draws = 100L, vars = NULL)
```

## Arguments

- fit:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- n_draws:

  Number of draws to return, taken evenly spaced through the retained
  iterations so the sample spans all chains.

- vars:

  Parameters to return; `NULL` for all of them.

## Value

A data frame with `n_draws` rows and one column per parameter.

## Examples

``` r
head(gc_sample_mcmc(gc_example_fit()$fit, n_draws = 5))
#>      N_eff[Agago] N_eff[Amolatar] N_eff[Arua] N_eff[Hoima] N_eff[Jinja]
#> 1       11.746364       11.746364   11.746364    11.746364    11.746364
#> 2001    18.642430       18.642430   18.642430    18.642430    18.642430
#> 4000     9.086588        9.086588    9.086588     9.086588     9.086588
#> 6000    10.014352       10.014352   10.014352    10.014352    10.014352
#> 8000    12.445477       12.445477   12.445477    12.445477    12.445477
#>      N_eff[Kaabong] N_eff[Kanungu] N_eff[Kapchorwa] N_eff[Kasese]
#> 1         11.746364      11.746364        11.746364     11.746364
#> 2001      18.642430      18.642430        18.642430     18.642430
#> 4000       9.086588       9.086588         9.086588      9.086588
#> 6000      10.014352      10.014352        10.014352     10.014352
#> 8000      12.445477      12.445477        12.445477     12.445477
#>      N_eff[Katakwi] N_eff[Koboko] N_eff[Kole] N_eff[Lamwo] N_eff[Mubende]
#> 1         11.746364     11.746364   11.746364    11.746364      11.746364
#> 2001      18.642430     18.642430   18.642430    18.642430      18.642430
#> 4000       9.086588      9.086588    9.086588     9.086588       9.086588
#> 6000      10.014352     10.014352   10.014352    10.014352      10.014352
#> 8000      12.445477     12.445477   12.445477    12.445477      12.445477
#>      N_eff[Rukiga] N_eff[Tororo]          u log_N_eff log_sigma2         nu
#> 1        11.746364     11.746364 0.00412979  2.463544         NA 0.02135411
#> 2001     18.642430     18.642430 0.11613084  2.925440         NA 0.02414602
#> 4000      9.086588      9.086588 0.01638129  2.206799         NA 0.03616490
#> 6000     10.014352     10.014352 0.15170491  2.304019         NA 0.02838987
#> 8000     12.445477     12.445477 0.26204102  2.521357         NA 0.04510132
#>                S sigma     N_eff intro_t_shape p_beyond_baseline
#> 1    0.004138329    NA 11.746364      2.043884         0.3102498
#> 2001 0.123142816    NA 18.642430      1.964712         0.3103906
#> 4000 0.016516197    NA  9.086588      2.204816         0.3097906
#> 6000 0.163816757    NA 10.014352      1.393728         0.3087615
#> 8000 0.299579851    NA 12.445477      1.562884         0.3098745
```
