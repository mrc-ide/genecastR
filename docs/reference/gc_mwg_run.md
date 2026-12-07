# Blocked Metropolis-within-Gibbs for the Poisson model with t\*

Blocked Metropolis-within-Gibbs for the Poisson model with t\*

## Usage

``` r
gc_mwg_run(
  demes,
  M,
  T,
  n_iter,
  warm,
  z0,
  u0,
  nu0,
  step_z,
  step_u,
  step_nu,
  prior,
  target,
  founding = 0L,
  intro_t_p = -1,
  shared = FALSE,
  u_mode = 0L,
  nu_mode = 0L,
  inflow = 0L,
  intro_t_negbin = FALSE,
  intro_t_tmin = as.integer(c()),
  intro_t_mu = as.numeric(c()),
  intro_t_r0 = 1,
  intro_t_shape_rate = 1,
  intro_t_learn_shape = TRUE,
  intro_t_learn_mean = FALSE,
  intro_t_mu0 = 0,
  intro_t_logmu_sd = 0.5,
  chain = 1L,
  refresh = 0L
)
```

## Arguments

- demes:

  Per-deme observations, as
  [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md)`$deme_data()`
  returns.

- M:

  Lattice steps per unit time.

- T:

  Number of lattice steps.

- n_iter:

  Sweeps to run, warm-up included.

- warm:

  Warm-up sweeps; step sizes adapt only within these.

- z0:

  Starting log effective sizes, one per deme.

- u0, nu0:

  Starting values for the shared parameters.

- step_z, step_u, step_nu:

  Starting random-walk scales.

- prior:

  Named list of prior settings.

- target:

  Acceptance rate the adaptation aims at.

- founding:

  `0` for a single copy at `t*`, `1` for a Poisson draw.

- chain:

  Chain number, used only to label progress lines.

- refresh:

  Sweeps between progress lines; `0` prints nothing. Lines are appended
  rather than rewritten in place, because forked chains share one output
  stream.

## Value

A list with the draws, the acceptance rates, the final step sizes and
the count of proposals rejected by the bounds before any likelihood was
evaluated.
