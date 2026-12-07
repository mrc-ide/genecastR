# Smoothed and projected quantities from a fit

Built by
[GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md)`$project()`.
Inside the observation window these are *smoothed* – every survey in the
deme, later ones included, informs the state at each step – and beyond
the last survey they are projections from the same kernel, started from
the smoothed lattice distribution at the last step.

`p_present` can nevertheless step at the join, and the step can be
large. A survey at the final step is a hard constraint that the smoother
obeys and the projection does not: a deme seen positive there has
`p_present = 1` at `T` and less immediately after, because extinction
becomes possible again. A deme carrying mass at zero jumps the other
way, since a fraction `1 - exp(-lambda)` of that mass – a quarter to a
third at the fitted influx – arrives in a single step. On the Ugandan
panel the jump runs from -0.13 to +0.09. It is a property of the model,
not an artefact of stitching two calculations together: the lattice
distribution itself is propagated continuously.

## Two kinds of interval

`f_q*` are posterior predictive quantiles of the latent frequency:
`theta`, the latent path and the Wright-Fisher noise are all integrated
out, so `f_q97.5` is a predictive bound on the frequency itself.
`p_present_q*` are quantiles of `P(present | X, theta)` **across
draws**: everything but `theta` is integrated out, so they say how well
the data pin a probability, not how uncertain the outcome is. Presence
is a Bernoulli whose probability is itself uncertain, and
`Var(1) = E[p(1-p)] + Var(p)`; the `p_present_q*` columns show only the
second term.

## What is unconditional

The `f_*` columns carry the atom at zero: it has mass `1 - p_present`,
so any quantile below that level is exactly `0`, and a band resting on
zero means absence is the likelier state rather than a frequency near
zero.

## The two introduction-time columns

Under `founding = "rate"` the first presence time is no longer `t*`: the
deme joins the flow process at `t*` and may sit empty for a while, so
`pmf_tfirst` is the posterior for `t*` and `T_first` from sampled paths
is a later, separate quantity.

`pmf_tfirst` is free and exact. In this model the founding event
deposits a copy at `t*` and nothing is present before it, so the first
presence time *is* `t*`, which the likelihood already marginalises
analytically. `pmf_test` is a path functional – no marginal of the
smoother says when the excursion carrying the first detected copy began
– so it needs `n_paths > 0` and is `NA` otherwise. Walk back from the
first survey with a non-zero count until the deme is empty: that is
where the lineage which was actually seen began. It is a proper
distribution in a deme that was detected and absent in one that was not,
there being no observed lineage to date, and it does not condition on
survival – the lineage that was seen need not be the one still present
at `T`. It is bounded above by the detection that defines it and below
by `t*`. Both are zero on projected rows, not `NA`: `t*` is supported on
`1..T` only, and that is the documented limitation of this model rather
than missing information.

## Public fields

- `curves`:

  One row per deme and step; see the class documentation.

- `demes`:

  One row per deme, for what has no time index. Carries
  `p_intro_t_beyond`, the posterior probability that the variant had not
  reached THAT deme within the record, given its own surveys – zero
  under the uniform prior on `t*`, and zero for any deme ever seen
  positive. Not to be confused with the fit's `p_beyond_baseline`, which
  is the same probability for a deme with no data and is a transform of
  `theta` alone.

- `surveys`:

  The observations, carried through for plotting.

- `thresholds`:

  The exceedance thresholds, so callers select columns by lookup rather
  than by matching column names.

- `probs`:

  The quantile levels used for `f_q*`.

- `joint`:

  `T x T x D` array of `p(T_first = i, T_est = j)`, or `NULL` when no
  paths were sampled. Supported on `j >= i` only, and its diagonal is
  the probability that the lineage which was detected is the one that
  originally arrived – a quantity neither marginal can give, and free,
  because every sampled path carries both times.

- `settings`:

  Horizon, draw count, seed and lattice settings.

## Methods

### Public methods

- [`GCProjection$new()`](#method-GCProjection-initialize)

- [`GCProjection$print()`](#method-GCProjection-print)

- [`GCProjection$clone()`](#method-GCProjection-clone)

------------------------------------------------------------------------

### `GCProjection$new()`

Assemble the tables. Called by
[GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md)`$project()`.

#### Usage

    GCProjection$new(
      fit,
      horizon = 3,
      n_draws = 120L,
      thresholds = c(0.01, 0.05, 0.1),
      probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
      nbins = 250L,
      n_paths = 0L
    )

#### Arguments

- `fit`:

  The [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).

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

  Paths sampled per deme per draw for `T_est`. Zero skips the path
  sampler and leaves the `*_test` columns `NA`; that is the fast path,
  and everything else is unaffected.

------------------------------------------------------------------------

### `GCProjection$print()`

Print a compact description.

#### Usage

    GCProjection$print(...)

#### Arguments

- `...`:

  Ignored.

------------------------------------------------------------------------

### `GCProjection$clone()`

The objects of this class are cloneable with this method.

#### Usage

    GCProjection$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.
