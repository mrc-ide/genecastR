# The fitted Ugandan panel

The single example fit that every tutorial is built on: the shipped
panel under the default negative binomial prior on `t*`, with
`intro_t_min = 2010` and `intro_t_mean = 2020`, four chains of 4000 with
2000 warm-up, and a projection carrying sampled paths so the
introduction-time outputs are available.

## Usage

``` r
gc_example_fit()
```

## Value

A list with `fit`, a
[GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md), and
`pr`, a
[GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

## Details

There is deliberately only one. An earlier release shipped a second fit
under the geometric prior; that prior is still available through
`gc_control(intro_t = "geometric")`, but it is no longer the default and
no longer has a stored fit, so the tutorials cannot drift apart by
quietly showing two different models.

See `data-raw/example_fit.R` for the call that produced it. Note that R6
objects serialise their methods, so any change to a
[GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md) method
needs that script re-run before the stored fit shows the new behaviour.

## Examples

``` r
z <- gc_example_fit()
z$fit$summary()
#>            variable        mean      median          sd         mad          q5
#> 1                 u  0.16785325  0.18192374 0.161250149 0.151241522 -0.12189814
#> 2                 S  0.19789266  0.19952273 0.188189388 0.181346642 -0.11476146
#> 3                nu  0.03269705  0.03140809 0.012044546 0.011868196  0.01534305
#> 4             N_eff 15.17455346 13.97690865 6.093529906 5.513352150  7.65115617
#> 5     intro_t_shape  1.72057024  1.49021540 0.720133835 0.492052531  1.04965385
#> 6 p_beyond_baseline  0.30737380  0.30819949 0.003252973 0.002852172  0.30266686
#>           q95     rhat  ess_bulk ess_tail
#> 1  0.40870718 1.004303 1123.4627 1290.803
#> 2  0.50487101 1.004295 1123.4627 1290.803
#> 3  0.05489649 1.003200 1145.6117 1310.637
#> 4 26.99791610 1.003289  945.1976 1483.914
#> 5  3.16727119 1.001423  995.4304 1194.630
#> 6  0.31045351 1.001993 1290.4406 1301.528
```
