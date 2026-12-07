# Per-step selection coefficient from the per-unit-time log growth advantage

With `u = log(1 + S)` and `S` the advantage per unit time, a step of
`1/M` carries `alpha = exp(u / M) - 1`.

## Usage

``` r
gc_alpha(u, M)
```

## Arguments

- u:

  Log growth advantage per unit time.

- M:

  Lattice steps per unit time.

## Value

Per-step selection coefficient.
