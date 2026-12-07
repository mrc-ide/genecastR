# Per-step Poisson mean from the per-unit-time influx frequency

`nu` is an influx in frequency units per unit time, so a deme of size
`N_eff` receives `lambda = nu * N_eff` copies per step. Holding this
fixed is what keeps the rate of established introductions close to
invariant in the resolution `M`: a single copy establishes with
probability of order `2 * alpha`, which falls as `1 / M`, while the
arrival count per unit time rises as `M`.

## Usage

``` r
gc_lambda(nu, neff)
```

## Arguments

- nu:

  Influx in frequency units per unit time.

- neff:

  Effective size, `exp(z)`.

## Value

Per-step Poisson mean, one per deme.
