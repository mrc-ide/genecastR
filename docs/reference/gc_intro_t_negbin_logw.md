# Log-weights for a shifted negative binomial introduction time

`t* = tmin + NegBin(mu, r)` in steps, with `mu` the mean of the offset
and `r` its size, so `Var = mu + mu^2/r`. Setting `r` to 1 recovers the
geometric, and as `r` grows the law tends to Poisson. Because the
backward pass never sees the prior, these weights are all that
distinguishes one law on `t*` from another.

## Usage

``` r
gc_intro_t_negbin_logw(T, tmin, mu, r)
```

## Arguments

- T:

  Number of lattice steps.

- tmin:

  Earliest step the arrival may fall on, at least 1.

- mu:

  Mean of the offset from `tmin`, in steps.

- r:

  Size of the negative binomial; `1` gives the geometric.

## Value

`T + 1` log-weights: `log p(t* = t)` for `t = 1..T`, then
`log p(t* > T)`.
