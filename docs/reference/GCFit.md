# A fitted Wright-Fisher introduction model

Runs blocked Metropolis-within-Gibbs against the exact likelihood.
Because the likelihood is exact rather than estimated, this is ordinary
Metropolis-within-Gibbs and not a pseudo-marginal scheme: the acceptance
ratio uses the true value.

Chains start dispersed on purpose, over a fortyfold range in the influx
and across the sign of `u`, so that the convergence diagnostic has
something to detect.

The model window is derived, not supplied. Under the default
`intro_t = "negbin"` the panel is re-anchored so that step 1 falls on
the earliest arrival the prior allows – `intro_t_min`, or the smallest
of them when it varies by deme – and never later than the first survey.
There is nothing to tune: asking for an arrival as early as 2010 *is*
asking for a window that reaches back to 2010. The window actually
fitted is always `fit$data`.

## Public fields

- `data`:

  The [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md)
  the model was fitted to.

- `draws`:

  A
  [`posterior::draws_array`](https://mc-stan.org/posterior/reference/draws_array.html):
  iterations x chains x variables, warm-up already discarded.

- `control`:

  The settings used, from
  [gc_control](https://mrc-ide.github.io/genecastR/reference/gc_control.md).

- `info`:

  Per-chain acceptance rates, final step sizes, guard rejections and run
  time.

## Methods

### Public methods

- [`GCFit$new()`](#method-GCFit-initialize)

- [`GCFit$summary()`](#method-GCFit-summary)

- [`GCFit$project()`](#method-GCFit-project)

- [`GCFit$clear_cache()`](#method-GCFit-clear_cache)

- [`GCFit$intro_t()`](#method-GCFit-intro_t)

- [`GCFit$print()`](#method-GCFit-print)

- [`GCFit$get_posterior_prev()`](#method-GCFit-get_posterior_prev)

- [`GCFit$estimate_Bayesian()`](#method-GCFit-estimate_Bayesian)

- [`GCFit$sample_mcmc()`](#method-GCFit-sample_mcmc)

- [`GCFit$plot_prev()`](#method-GCFit-plot_prev)

- [`GCFit$plot_prev_projection()`](#method-GCFit-plot_prev_projection)

- [`GCFit$clone()`](#method-GCFit-clone)

------------------------------------------------------------------------

### `GCFit$new()`

Fit the model.

#### Usage

    GCFit$new(
      data,
      chains = 4L,
      iter = 3000L,
      warmup = NULL,
      seed = 1L,
      control = gc_control(),
      cores = 1L,
      progress = interactive(),
      quiet = FALSE
    )

#### Arguments

- `data`:

  A [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md).

- `chains`:

  Number of chains.

- `iter`:

  Sweeps per chain, warm-up included.

- `warmup`:

  Warm-up sweeps; defaults to a third of `iter`. Step sizes adapt only
  within these, and the draws are discarded.

- `seed`:

  Base seed; chain `i` uses `seed + i`.

- `control`:

  Settings from
  [gc_control](https://mrc-ide.github.io/genecastR/reference/gc_control.md).

- `cores`:

  Chains to run at once. Chains are independent, so this is the cheapest
  speedup available. The default of 1 is deliberate: package checks must
  not take more than two cores, and a caller who wants more should say
  so.

- `progress`:

  Per-chain progress reporting. `TRUE` prints about twenty lines per
  chain, a single positive number sets the sweeps between lines, and
  `FALSE` prints none; the default reports only in an interactive
  session, so checks and knitted documents stay clean. The lines are
  appended rather than rewritten in place and interleave across chains,
  because forked chains share one output stream – an in-place bar would
  have them overwriting each other. `quiet` overrides this. Note that
  output from forked workers does not reach the console in some front
  ends, RStudio among them, and a socket cluster (the Windows path)
  discards it entirely; `cores = 1` always reports.

- `quiet`:

  Suppress progress messages.

------------------------------------------------------------------------

### `GCFit$summary()`

Posterior summary with convergence diagnostics.

#### Usage

    GCFit$summary(vars = NULL)

#### Arguments

- `vars`:

  Variable names; defaults to the shared parameters, each on the scale
  it is reported on rather than the scale it is sampled on. Pass `NULL`
  for every variable, `"mu"` and `"log_sigma2"` included.

#### Returns

A data frame, one row per variable, from the **posterior** package –
split-Rhat and both effective sample sizes, not hand-rolled.

------------------------------------------------------------------------

### `GCFit$project()`

Smoothed curves, projections and the exceedance table.

Memoised: a second call with the same arguments returns the stored
object rather than recomputing it. That is why this class has reference
semantics.

#### Usage

    GCFit$project(
      horizon = 3,
      n_draws = 120L,
      thresholds = c(0.01, 0.05, 0.1),
      probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
      nbins = 250L,
      n_paths = 0L
    )

#### Arguments

- `horizon`:

  Time units to project beyond the last step.

- `n_draws`:

  Posterior draws to average over.

- `thresholds`:

  Frequencies at which to report exceedance.

- `probs`:

  Quantile levels for the frequency columns.

- `nbins`:

  Bins for the frequency density.

- `n_paths`:

  Paths per deme per draw for `T_est`. Zero (the default) skips the path
  sampler: `T_first` is analytic and costs nothing, `T_est` is the only
  expensive output here.

#### Returns

A
[GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

------------------------------------------------------------------------

### `GCFit$clear_cache()`

Drop everything memoised by `$project()`.

#### Usage

    GCFit$clear_cache()

------------------------------------------------------------------------

### `GCFit$intro_t()`

Posterior over the introduction time.

Analytic, not sampled: each draw's contribution is a normalisation of
the backward row the likelihood already sums, so this carries no
Monte-Carlo error beyond the posterior draws themselves.

#### Usage

    GCFit$intro_t(n_draws = 200L)

#### Arguments

- `n_draws`:

  Draws to average over, evenly spaced through the chains.

#### Returns

A data frame with `deme`, `step`, `time` and `prob`, one row per deme
and step inside the record. Its `"p_beyond"` attribute holds, per deme,
the probability that `t*` postdates the record – zero under the uniform
prior, and zero for any deme ever seen positive. `prob` and `p_beyond`
together sum to one.

------------------------------------------------------------------------

### `GCFit$print()`

Print a compact description.

#### Usage

    GCFit$print(...)

#### Arguments

- `...`:

  Ignored.

------------------------------------------------------------------------

### `GCFit$get_posterior_prev()`

Alias for `$project()`, named after the original genecastR's
`get_posterior_prev()`.

#### Usage

    GCFit$get_posterior_prev(horizon = 3, ...)

#### Arguments

- `horizon`:

  Years to project past the last survey.

- `...`:

  Passed to `$project()`.

#### Returns

A
[GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md).

------------------------------------------------------------------------

### `GCFit$estimate_Bayesian()`

Credible intervals on the fitted parameters, named after the original
genecastR's `estimate_Bayesian()`.

#### Usage

    GCFit$estimate_Bayesian(vars = "S", probs = c(0.025, 0.5, 0.975))

#### Arguments

- `vars`:

  Parameters to report; the default is the growth advantage.

- `probs`:

  Quantiles to return.

#### Returns

A data frame, one row per parameter.

------------------------------------------------------------------------

### `GCFit$sample_mcmc()`

A sample of posterior parameter draws, named after the original
genecastR's `sample_mcmc()`.

#### Usage

    GCFit$sample_mcmc(n_draws = 100L, vars = NULL)

#### Arguments

- `n_draws`:

  Number of draws to return.

- `vars`:

  Parameters to return; `NULL` for all.

#### Returns

A data frame with one row per draw.

------------------------------------------------------------------------

### `GCFit$plot_prev()`

The observed surveys, with no model over them.

#### Usage

    GCFit$plot_prev(demes = NULL, ...)

#### Arguments

- `demes`:

  Sites to show; `NULL` for all.

- `...`:

  Passed to
  [`gc_plot_data()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_data.md).

#### Returns

A ggplot.

------------------------------------------------------------------------

### `GCFit$plot_prev_projection()`

The fitted and projected frequency over the surveys.

#### Usage

    GCFit$plot_prev_projection(horizon = 3, demes = NULL, ...)

#### Arguments

- `horizon`:

  Years to project past the last survey.

- `demes`:

  Sites to show; `NULL` for all.

- `...`:

  Passed to
  [`gc_plot_frequency()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md).

#### Returns

A ggplot.

------------------------------------------------------------------------

### `GCFit$clone()`

The objects of this class are cloneable with this method.

#### Usage

    GCFit$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
# \donttest{
d <- gc_example_data()
#> 16 row(s) with n == 0 dropped (no information).
fit <- GCFit$new(d, chains = 2, iter = 400)
#> Error: `intro_t_min` is required: a fit must state when the variant could have arrived.
#> Pass one value for the whole panel, e.g. gc_control(intro_t_min = 2010, intro_t_mean = 2020), or a vector naming every deme.
fit$summary()
#> Error: object 'fit' not found
# }
```
