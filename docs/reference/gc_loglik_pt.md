# Per-deme log-likelihood, introduction time marginalised

Per-deme log-likelihood, introduction time marginalised

## Usage

``` r
gc_loglik_pt(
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

`log p(X_d | theta)` for each deme, with `t*` uniform on `1..T` and
integrated out.
