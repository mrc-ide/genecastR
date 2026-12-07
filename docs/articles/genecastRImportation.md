# genecastR: estimating importation times

An allele is very unlikely to be detected the moment it arrives since
surveys are sparse. Moreover it might be present, but missed by a survey
if its sample size is small, and by the time a survey does pick it up it
may have been present for some time, albeit at a low frequency. The
package genecastR treats the time of importation at each deme as an
unknown parameter and estimates it alongside selection, so one can ask
when the allele actually arrived rather than when it first was detected
by a survey.

This tutorial covers how genecastR can be used to answer:

- **When did the allele arrive at each deme?**
- **Was the lineage we detected the first arrival, or a later one?**
- **How sensitive is the analysis to our prior choices?**

It assumes you have read
[`vignette("genecastRSelection", "genecastR")`](https://mrc-ide.github.io/genecastR/articles/genecastRSelection.md),
which covers the data format, fitting and projection.

## The data

``` r

library(genecastR)
d <- gc_example_data(M = 16)
#> 16 row(s) with n == 0 dropped (no information).
```

``` r

gc_plot_prev(d)
```

![](genecastRImportation_files/figure-html/unnamed-chunk-2-1.png)

Each district in which the allele was detected has a **first positive
survey**, and whatever was detected must have arrived before it. Two
districts, Jinja and Kanungu, were never positive, so they have no such
bound at all. In the case a deme has positive cases in its survey, an
estimated arrival time must lie before this detection time. In the case
where a deme has no positive surveys, we can ask questions about if it
has arrived, but not been detected, or when it might arrive in the
future.

## The arrival prior

Because the allele may have arrived before surveillance began, we have
to say how far back the model is allowed to look, and what it should
believe about arrival within that window. Two arguments do this.

- The parameter `intro_t_min` is the earliest possible arrival time.
  Nothing before it is given any probability.
- The parameter `intro_t_mean` is our prior belief of the mean arrival
  time, averaged across demes.

By default the arrival time is given a negative binomial law offset from
`intro_t_min`, whose shape is itself estimated; `gc_control(intro_t = )`
offers a geometric or a uniform alternative. The shape matters less than
the two bounds, and it is the two bounds you should expect to defend.

Some example choices give the following prior shapes.

``` r

library(ggplot2)

prior_shape <- function(t_min, t_mean, shape = 2, M = 16,
                        t0 = 2010, t_end = 2022) {
  T  <- M * (t_end - t0)
  lw <- gc_intro_t_negbin_logw(T, M * (t_min - t0),
                               M * (t_mean - t_min), shape)
  data.frame(time  = t0 + seq_len(T) / M,
             dens  = exp(lw[seq_len(T)]) * M,
             panel = sprintf("min %d, mean %d  (%.0f%% after 2022)",
                             t_min, t_mean, 100 * exp(lw[T + 1L])))
}

pri <- rbind(prior_shape(2010, 2020),
             prior_shape(2010, 2014),
             prior_shape(2014, 2020))
pri$panel <- factor(pri$panel, levels = unique(pri$panel))

ggplot(pri, aes(time, dens)) +
  geom_area(fill = "grey85") +
  geom_line(linewidth = .6) +
  facet_wrap(~panel, nrow = 1) +
  scale_x_continuous(breaks = c(2010, 2015, 2020)) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(size = 8, face = "bold")) +
  labs(x = "year", y = "prior density per year")
```

![](genecastRImportation_files/figure-html/prior-1.png)

This tutorial uses the left panel, `intro_t_min = 2010` and
`intro_t_mean = 2020`. The distribution is right-skewed, so its peak
sits near 2015 rather than at the mean of 2020. And about 31% of its
mass falls after the last survey, which captures the possibility that a
deme never has an importation of the allele.

``` r

fit <- gc_run_mcmc(d, chains = 4, iter = 4000, warmup = 2000, cores = 4,
                   control = gc_control(intro_t_min = 2010,
                                        intro_t_mean = 2020))
```

``` r

stored <- gc_example_fit()
fit <- stored$fit
pr  <- stored$pr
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

The arrival-time output is carried by the projection, and the second of
the two times below needs sampled paths:

``` r

pr <- gc_get_posterior_prev(fit, horizon = 3, n_draws = 400, n_paths = 400)
```

Without `n_paths` you still get the first of the two times, but not the
second.

## Two different arrival times

The model gives two distinct answers, and they mean different things.

The time $`t^*`$ is when the allele **first reached the deme**,
including arrivals that died out again without ever being sampled.

The time $`T_\mathrm{est}`$ is when the **lineage that was actually
detected** got started.

The two coincide when an allele arrives once and persists. They diverge
whenever it arrives, dies out locally, and arrives again, which in a
small effective population at low frequency is common. So $`t^*`$
answers “when did this allele first show up here?”, while
$`T_\mathrm{est}`$ answers “how long has the lineage we detected been
here?”.

## Estimating arrival times

### Cumulative distributions

The package provides a plotting function for both arrival times through
time:

``` r

gc_plot_times(pr, "cdf")
```

![](genecastRImportation_files/figure-html/unnamed-chunk-5-1.png)

Each curve is a cumulative distribution, so the year at which it crosses
0.5 is a median estimate. The dashed line marks the first positive
survey, and every curve completes before it, as it must. In Lamwo the
allele is estimated to have arrived around 2013 against a first positive
in 2016; in Koboko, around 2016 against 2020; in Kasese, around 2019
against 2022. Across this panel the allele was circulating for roughly
two and a half to five years before surveillance caught it. Dating
arrival by first detection would be several years late more or less
everywhere.

Where they nearly coincide the allele was found soon after it arrived,
and the detected lineage is probably the original one. Where the $`t^*`$
curve climbs years before the $`T_\mathrm{est}`$ curve — Kapchorwa is
the clearest case, with $`t^*`$ around 2016 but the detected lineage
starting around 2021 — whatever arrived first most likely died out.

Every plot in this tutorial takes `demes` to show a single deme, which
is what you want when the job is to read a date off rather than compare
across the panel:

``` r

gc_plot_times(pr, "cdf", demes = "Agago")
```

![](genecastRImportation_files/figure-html/unnamed-chunk-6-1.png)

Agago was first positive in 2017. Its $`t^*`$ has a median of 2014.1 and
its $`T_\mathrm{est}`$ a median of 2016.3, so the allele probably
reached Agago about three years before anyone saw it, while the lineage
that was actually caught started only months before the survey that
caught it.

### Densities

``` r

gc_plot_times(pr, "pmf")
```

![](genecastRImportation_files/figure-html/unnamed-chunk-7-1.png)

The same information as densities, which makes the shape of each
estimate easier to judge. Note how asymmetric they are: most have a long
left tail, because a slightly earlier arrival is always possible if the
allele stayed rare, while a later arrival is sharply excluded by the
first positive survey.

``` r

gc_plot_times(pr, "pmf", demes = "Agago")
```

![](genecastRImportation_files/figure-html/unnamed-chunk-8-1.png)

Agago’s $`t^*`$ has a 90% interval of 2010.8 to 2016.6 — the lower end
sitting on the `intro_t_min` bound — while $`T_\mathrm{est}`$ runs only
from 2014.4 to 2016.9, pinned on the right by the 2017 detection.

### Was the detected lineage the first arrival?

With sampled paths the model can report the joint distribution of the
two times, and so the probability that they are the same event:

``` r

gc_plot_joint(pr)
```

![](genecastRImportation_files/figure-html/unnamed-chunk-9-1.png)

Mass on the diagonal is the probability that the lineage detected was
the original arrival. Mass below it is turnover: the allele arrived, was
lost, and came back. A concentrated diagonal means the arrival story is
simple; diffuse mass off the diagonal means the deme has probably seen
several independent importations, and the arrival date you would quote
depends on which question you meant. The strip reports the share of mass
on the diagonal.

``` r

gc_plot_joint(pr, demes = "Agago")
```

![](genecastRImportation_files/figure-html/unnamed-chunk-10-1.png)

Agago is a clear case of turnover: only about 14% of the mass is on the
diagonal, so the copy that was detected in 2017 is most likely *not* the
one that first arrived. This is the distinction that a single “arrival
date” would hide.

## Deme-specific arrival priors

A single `intro_t_min` and `intro_t_mean` for the whole panel is often
too blunt. Surveillance programmes usually know something about where
resistance was likely to appear first: proximity to a known focus,
border crossings, travel patterns. Both arguments take a vector named by
deme, and it must name *every* deme, since a partial vector would leave
the rest on a prior nobody chose.

``` r

north <- c("Koboko", "Arua", "Lamwo", "Kaabong", "Agago")
mid   <- c("Kole", "Amolatar", "Katakwi", "Mubende", "Tororo", "Jinja")
south <- c("Kanungu", "Rukiga", "Kasese", "Hoima", "Kapchorwa")
tmin  <- c(setNames(rep(2010, length(north)), north),
           setNames(rep(2011, length(mid)),   mid),
           setNames(rep(2012, length(south)), south))
tmean <- c(setNames(rep(2018, length(north)), north),
           setNames(rep(2020, length(mid)),   mid),
           setNames(rep(2022, length(south)), south))
```

``` r

fit <- gc_run_mcmc(d, chains = 4, iter = 4000, warmup = 2000, cores = 4,
                   control = gc_control(intro_t_min  = tmin,
                                        intro_t_mean = tmean))
```

Names are checked against the data, and an `intro_t_min` falling after a
deme’s own first positive survey is refused, since the two would
contradict one another.

These groupings are illustrative as a stand-in for the kind of local
knowledge a programme might hold.

## How sensitive is the analysis to the prior choices `intro_t_min`?

Here a good deal of the **lower tail** comes from `intro_t_min`: across
the detected districts the 5th percentile of $`t^*`$ sits between 2010.5
and 2011.8, which is to say pressed up against the 2010 bound that was
supplied. If the choice of `intro_t_min` is strongly informed by subject
matter expertise or biology, for example, then this is defensible, but
it should be recognised the analysis is subject to this modelling
decision.

The **medians and upper tails** are much better identified, because they
are pinned by the first positive survey and by how large the negative
samples before it were. Those are the numbers to quote.

In practice we recommend:

- Set `intro_t_min` informed by subject expertise.
- If unsure, perform a sensitivity analysis.
- Be aware that the lower tail of introduction times can be a product of
  the prior.

## Next

[`?gc_control`](https://mrc-ide.github.io/genecastR/reference/gc_control.md)
lists every model setting, including the hierarchical options for `S`,
`N_eff` and `nu` that this tutorial leaves shared, and
[`?genecastR`](https://mrc-ide.github.io/genecastR/reference/genecastR-package.md)
gives the model and its parameterisation.
