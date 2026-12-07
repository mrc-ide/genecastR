# Lattice size from a log effective size

The model is parameterised by `N_eff` per unit time; the lattice holds
`N_lat = M * N_eff` gene copies, and it must be a whole number, so the
likelihood is piecewise constant in `z`. Rounding is half-to-even,
matching the reference implementation; `floor(x + 0.5)` and truncation
are each self-consistent but give different lattices, and therefore
different likelihoods, at exact half-integers.

## Usage

``` r
gc_nlat(z, M)
```

## Arguments

- z:

  Log effective size, `log(N_eff)`.

- M:

  Lattice steps per unit time.

## Value

Integer lattice sizes, floored at 2. A lattice of 0 or 1 has no
interior, so there is nothing for selection or drift to act on.
