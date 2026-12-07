# Smoothed and projected quantities, averaged over posterior draws

Smoothed and projected quantities, averaged over posterior draws

## Usage

``` r
gc_project_pt(
  Z,
  U,
  NU,
  M,
  T,
  H,
  demes,
  thresholds,
  nbins,
  founding = 0L,
  intro_t_p = -1,
  intro_t_haz = NULL
)
```

## Arguments

- Z:

  Matrix of log effective sizes, draws by demes.

- U, NU:

  Vectors of `u` and `nu`, one per draw.

- M:

  Lattice steps per unit time.

- T:

  Steps in the observation window.

- H:

  Steps to project beyond it.

- demes:

  Per-deme observations, as
  [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md)`$deme_data()`
  returns.

- thresholds:

  Frequencies at which exceedance is reported.

- nbins:

  Bins for the frequency density.

- founding:

  `0` for a single copy at `t*`, `1` for a Poisson draw.

- intro_t_p:

  Per-step founding hazard; non-positive keeps the uniform prior. A
  positive value lets arrival postdate the record, and the un-founded
  mass is carried into the projection at the same hazard.

## Value

A list with `pres` (the posterior mean presence probability),
`pres_draws` (the per-draw trajectories the quantiles come from),
`fmean`, `dens` (the mixture density over draws, excluding the atom at
zero) and `exceed`.
