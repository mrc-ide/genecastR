# genecastR: selection, smoothing and projection

genecastR is an R package for modelling changes in allele prevalence
over time using genetic surveillance data. It estimates the strength of
selection acting on an allele while accounting for stochastic variation
due to genetic drift and for the allele being repeatedly introduced from
outside.

This tutorial covers how genecastR can be used to answer:

- **How strongly is the allele being selected?**
- **What was its prevalence at times you did not sample?**
- **What will its prevalence be in the future?**

## Installation

You can install genecastR from GitHub with:

``` r

# install.packages("remotes")
remotes::install_github("mrc-ide/genecastR")
```

Appending `@` and a release tag or commit pins a particular version:

``` r

remotes::install_github("mrc-ide/genecastR@<tag-or-commit>")
```

This is good practice if you want a script to keep working across
package updates. The package compiles C++, so installing from source
needs a working toolchain — Rtools on Windows, or the Xcode command line
tools on macOS.

``` r

library(genecastR)
```

## The data

genecastR works from one row per survey: a site, a time, the number of
samples tested and the number positive for the allele. The example panel
is sixteen Ugandan districts, surveyed annually from 2016 to 2022 for
the *pfkelch13* C469Y marker of artemisinin partial resistance.

``` r

d <- gc_example_data(M = 16)
#> 16 row(s) with n == 0 dropped (no information).
head(d$surveys, 4)
#>    deme time  x  n step          f          lo         hi
#> 1 Agago 2016  0 30   16 0.00000000 0.000000000 0.07967817
#> 2 Agago 2017  2 44   32 0.04545455 0.009564606 0.13791534
#> 3 Agago 2018  1 31   48 0.03225806 0.003502918 0.14103799
#> 4 Agago 2019 10 47   64 0.21276596 0.114978560 0.34467225
```

For your own data, point
[`gc_data()`](https://mrc-ide.github.io/genecastR/reference/gc_data.md)
at the relevant columns:

``` r

d <- gc_data(surveys, M = 16,
             cols = c(deme = "district", time = "year",
                      x = "n_positive", n = "n_tested"))
```

Two conveniences are worth knowing about. `time` may be a number or a
`Date`: a plain `2016` is taken as given, while `2016-07-01` becomes the
decimal year 2016.497. And rows where nothing was tested are dropped
with a message, since survey extracts routinely carry a row for a
site-year that was never sampled.

`M` sets the time resolution: how many steps the model takes per unit of
`time`. At `M = 16` on annual data the model moves in roughly three-week
steps. Finer is slower, and in practice the answers stop changing well
before the resolution becomes a concern, so 16 is a reasonable default
for annual data.

``` r

d
#> <GCData>
#>   demes    : 16 (Agago, Amolatar, Arua, ...)
#>   surveys  : 96 (42 non-zero)
#>   window   : 2015 to 2022   M = 16, T = 112 steps
#>   never positive: 2 deme(s) -- Jinja, Kanungu
```

You can visualise the data with
[`gc_plot_prev()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_prev.md):

``` r

gc_plot_prev(d)
```

![](genecastRSelection_files/figure-html/unnamed-chunk-7-1.png)

Already you can see the shape of the problem. A few districts rise to
appreciable prevalence; most hover at one or two positives out of a few
dozen samples; and two are never positive at all. With counts this
small, the year-to-year jumps tell you very little on their own — which
is exactly why a model that knows about drift and sampling noise is
worth fitting.

To look at one district on its own, pass `demes`:

``` r

gc_plot_prev(d, demes = "Agago")
```

![](genecastRSelection_files/figure-html/unnamed-chunk-8-1.png)

Every function in this tutorial is one of the package’s plain functions,
each taking the object it works on as its first argument. The fitted
object also carries equivalent `$` methods — `fit$plot_prev()` and so on
— which are more convenient when you are working interactively with one
fit.

Agago is the clearest case in the panel, and a good illustration of why
the noise matters. It found nothing in 30 samples in 2016, then two in
44, then rose to 33 of 79 — about 42% — by 2020, only to fall back to
16% in 2021 before recovering to 28% in 2022. The rise is real and it
carries much of the selection signal in the fit below. The 2021 dip
almost certainly is not: 8 out of 50 is entirely consistent with an
underlying frequency near 30%, and reading it as a decline would be
reading sampling noise.

## Estimating the selection coefficient

[`gc_run_mcmc()`](https://mrc-ide.github.io/genecastR/reference/gc_run_mcmc.md)
fits the model by Bayesian MCMC (Metropolis-within-Gibbs). The parameter
of interest is `S`, the **growth advantage**: the proportional change in
the allele’s frequency per unit time due to genic selection. An `S` of
0.2 means the allele grows about a fifth faster per year than a neutral
allele would; an `S` of zero means no advantage at all.

A fit of this size takes several minutes on four cores, so this tutorial
uses a stored result. The call that produced it was:

``` r

fit <- gc_run_mcmc(d, chains = 4, iter = 4000, warmup = 2000, cores = 4,
                   control = gc_control(intro_t_min = 2010,
                                        intro_t_mean = 2020))
```

``` r

stored <- gc_example_fit()
fit <- stored$fit
fit
#> <GCFit>  Poisson flow, t* t_min + negative binomial
#>           (t* = the first non-zero draw)
#>   data    : 16 demes, 96 surveys, M = 16, T = 192
#>   model   : S shared, N_eff shared, nu shared
#>   window  : 2010 to 2022, lead-in 96 steps
#>   chains  : 4 x 4000 (2000 warm-up), 8000 draws retained
#>   time    : 1250.0 s on 4 cores
#> 
#>           variable  median      q5     q95 rhat ess_bulk
#>                  u  0.1819 -0.1219  0.4087    1     1123
#>                  S  0.1995 -0.1148  0.5049    1     1123
#>                 nu  0.0314  0.0153  0.0549    1     1146
#>              N_eff 13.9769  7.6512 26.9979    1      945
#>      intro_t_shape  1.4902  1.0497  3.1673    1      995
#>  p_beyond_baseline  0.3082  0.3027  0.3105    1     1290
```

`chains`, `iter` and `cores` are the usual Markov chain settings,
defining the number of chains to run, their length, and how many cores
to spread them over. The two arguments passed to
[`gc_control()`](https://mrc-ide.github.io/genecastR/reference/gc_control.md)
must be chosen by the modeller. `intro_t_min` defines the first possible
time the allele could have been introduced, and `intro_t_mean` encodes a
prior belief about when it was most likely introduced. These can be made
deme-specific; see the importation tutorial for a thorough explanation.

### Reading the estimate

The chains should look like stationary noise, and the per-chain
posteriors should sit on top of one another. `rhat` provides a numerical
check of this, and should be near 1.00.

``` r

gc_plot_trace(fit, vars = "S", ncol = 1)
```

![](genecastRSelection_files/figure-html/unnamed-chunk-10-1.png)

``` r

gc_plot_mcmc_density(fit, vars = "S", ncol = 1)
```

![](genecastRSelection_files/figure-html/unnamed-chunk-11-1.png)

``` r

gc_estimate_Bayesian(fit)
#>   variable       Q2.5       Q50     Q97.5
#> 1        S -0.1706361 0.1995227 0.5734821
```

``` r

draws <- gc_sample_mcmc(fit, n_draws = 8000)
c(`P(S > 0)`    = mean(draws$S > 0),
  `P(S > 0.25)` = mean(draws$S > 0.25))
#>    P(S > 0) P(S > 0.25) 
#>    0.858625    0.383000
```

The model estimates a growth advantage of about 0.20 per year, with a
95% credible interval running from roughly $`-0.17`$ to $`0.57`$. The
probability that there is any advantage at all is about 86%, and the
probability that it exceeds 0.25 is about 38%.

Two further parameters come out of the same fit and can be analysed in
the same way. The parameter `N_eff` is the effective population size,
which sets how much the frequency wanders by drift alone. The parameter
`nu` is the rate of gene flow into a deme, and it applies *only while
that deme has no copies of the allele*. Once the allele is established
this model lets it evolve by selection and drift alone until it dies
out, and whether that is the right idealisation for your system is a
modelling judgement rather than something these data will settle.

## Smoothing: prevalence at times you did not sample

Surveys are sparse, so a question such as “what was the prevalence in
the months between the 2021 and 2022 samples?” has no survey to answer
it.
[`gc_get_posterior_prev()`](https://mrc-ide.github.io/genecastR/reference/gc_get_posterior_prev.md)
fills in the gaps and carries the model forward past the last survey, in
one object:

``` r

pr <- gc_get_posterior_prev(fit, horizon = 3, n_draws = 400, n_paths = 400)
```

``` r

pr <- stored$pr
pr
#> <GCProjection>
#>   3840 rows: 16 demes x 240 steps (192 smoothed, 48 projected)
#>   window   : 2010.062 to 2025
#>   draws    : 400, 400 paths each
#>   exceedance thresholds: 0.01, 0.05, 0.1
#>   P(t* beyond the record): mean 0.100, max 0.820
#> 
#>   at 2025: mean P(present) 0.794, mean median f 0.097
```

`horizon = 3` projects three years past the last survey. `n_draws` is
how many posterior draws the projection averages over, so the output
carries your uncertainty about `S`, `nu` and `N_eff` rather than
conditioning on a single best estimate — which is what keeps the
reported intervals faithful to what the fit actually knows. `n_paths`
additionally simulates trajectories, which the importation tutorial
needs; you can leave it at zero if you only want prevalence.

``` r

gc_plot_prev_projection(pr)
```

![](genecastRSelection_files/figure-html/unnamed-chunk-15-1.png)

Inside the survey window the curves are **smoothed**. That word is doing
real work here: the estimate at any time uses *every* survey at that
site, including later ones. A district with nothing in 2018 and three
positives in 2019 is credited with some prevalence in 2018, because the
allele does not appear from nothing. Smoothing in this sense is
interpolation backwards as well as forwards, and it is why the curves do
not simply connect the observed points.

Past the last survey the same model carries the state forward with no
further data to inform the prevalence distribution, and the intervals
widen accordingly. Notice how differently they widen by district. Where
prevalence is already appreciable — Agago, Lamwo, Katakwi — the
projection stays high and the band is comparatively tight. Where the
allele has been seen only once or twice there is far less to constrain
it, and the band spreads across most of the range.

Like
[`gc_plot_prev()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_prev.md),
it takes `demes` to show one site:

``` r

gc_plot_prev_projection(pr, demes = "Agago")
```

![](genecastRSelection_files/figure-html/unnamed-chunk-16-1.png)

### Probability of presence

The package provides a plotting function for the posterior probability
that an allele was (or will be) present through time:

``` r

gc_plot_present(pr)
```

![](genecastRSelection_files/figure-html/unnamed-chunk-17-1.png)

Letting $`f_t`$ be the frequency at time $`t`$, this plot shows the
posterior probability $`p(f_t > 0)`$: the chance that the deme holds at
least one copy.

The two districts never found positive are an interesting case. Under
this arrival prior their presence probability settles low rather than
near a half, because a prior with a mean arrival of 2020 already places
much of its mass after the surveys end. This highlights how much the
prior choices of `intro_t_min` and `intro_t_mean` can matter to the
model’s output.

### Exceedance probabilities

For policy the question might not be the expected prevalence but the
chance of crossing a threshold:

``` r

gc_plot_exceed(pr)
```

![](genecastRSelection_files/figure-html/unnamed-chunk-18-1.png)

These are $`p(f_t > \text{threshold})`$ for the thresholds set in
[`gc_get_posterior_prev()`](https://mrc-ide.github.io/genecastR/reference/gc_get_posterior_prev.md),
by default 1%, 5% and 10%. Read down a district and you get its risk
profile: Agago is near-certain to be above 10%, while the never-positive
districts sit low on all three curves but not at zero.

## Next

[`vignette("genecastRImportation", "genecastR")`](https://mrc-ide.github.io/genecastR/articles/genecastRImportation.md)
walks through the package’s other main functionality: arrival time
estimation.
