# Banded kernel statistics

Diagnostic: how much of the dense kernel is numerically live.

## Usage

``` r
gc_band_stats(N, alpha, lambda)
```

## Arguments

- N:

  Lattice size.

- alpha:

  Per-step selection coefficient.

- lambda:

  Per-step Poisson mean for the empty state.

## Value

A list with the mean and maximum band width, the dense width, and the
fraction of entries retained.
