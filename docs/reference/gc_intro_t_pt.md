# Posterior over the introduction time, for one parameter draw

Analytic: a normalisation of the same backward row the likelihood sums.
The introduction time is never instantiated, so this carries no
Monte-Carlo error.

## Usage

``` r
gc_intro_t_pt(
  Nlat,
  alpha,
  lambda,
  T,
  demes,
  founding = 0L,
  intro_t_p = -1,
  intro_t_logw = NULL
)
```

## Arguments

- Nlat:

  Integer vector of lattice sizes, one per deme.

- alpha:

  Per-step selection coefficient, shared.

- lambda:

  Numeric vector of per-step Poisson means, one per deme.

- T:

  Number of lattice steps.

- demes:

  List of per-deme observations, as
  [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md)`$deme_data()`
  returns: `step`, `x`, `n` and `cut`.

- founding:

  `0` for a single copy deposited at `t*`, `1` for a Poisson draw, which
  makes `t*` the step from which the arrival rate is positive rather
  than the arrival itself.

- intro_t_p:

  Per-step founding hazard. Non-positive keeps the uniform prior on
  `t*`, under which the deme is founded inside the window with
  probability one. A positive value makes `t*` geometric, so arrival may
  fall beyond the record.

## Value

A `D x (T+1)` matrix; row `d` is `p(t* = t | X_d, theta)` for `t = 1..T`
with a final column holding `p(t* > T | X_d, theta)`, the probability
the variant had not reached the deme within the record. The row sums to
one. Under the uniform prior that last column is zero.
