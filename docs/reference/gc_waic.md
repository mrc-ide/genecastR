# Widely applicable information criterion

WAIC is computed at the **deme** level, not the survey level. The
likelihood marginalises each deme's whole latent path, so it does not
factorise over that deme's surveys: there are as many terms as there are
demes, and no more. That makes the standard errors crude, and it makes a
comparison between two models that are not the best one need its own
standard error rather than the difference of two columns.

## Usage

``` r
gc_waic(fit, n_draws = 500L)
```

## Arguments

- fit:

  A [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

- n_draws:

  Posterior draws to use, thinned evenly.

## Value

A list with `waic`, `elpd`, `lppd`, `p_waic`, the per-deme `pointwise`
contributions and `se`, the standard error of `waic` across demes.

## Examples

``` r
# \donttest{
z <- gc_example_fit()
gc_waic(z$fit)
#> $waic
#> [1] 323.1235
#> 
#> $elpd
#> [1] -161.5618
#> 
#> $lppd
#> [1] -159.7022
#> 
#> $p_waic
#> [1] 1.859599
#> 
#> $se
#> [1] 59.29573
#> 
#> $n_draws
#> [1] 500
#> 
#> $pointwise
#>         deme        lppd      p_waic        elpd
#> 1      Agago -22.4630029 0.177712105 -22.6407150
#> 2   Amolatar  -5.7240498 0.071884516  -5.7959343
#> 3       Arua  -7.6312592 0.020648817  -7.6519080
#> 4      Hoima  -8.4410718 0.389351532  -8.8304233
#> 5      Jinja  -0.9796821 0.003324406  -0.9830065
#> 6    Kaabong -16.1169324 0.047202574 -16.1641350
#> 7    Kanungu  -0.9246027 0.004007251  -0.9286100
#> 8  Kapchorwa  -5.2054012 0.033125332  -5.2385265
#> 9     Kasese  -6.6665770 0.086473154  -6.7530502
#> 10   Katakwi -15.9834982 0.419981585 -16.4034798
#> 11    Koboko  -6.9164381 0.104704112  -7.0211422
#> 12      Kole -19.3871310 0.189021497 -19.5761525
#> 13     Lamwo -24.2960861 0.225383338 -24.5214695
#> 14   Mubende  -7.6583264 0.040220830  -7.6985472
#> 15    Rukiga  -3.4272915 0.020794415  -3.4480859
#> 16    Tororo  -7.8808198 0.025763559  -7.9065834
#> 
# }
```
