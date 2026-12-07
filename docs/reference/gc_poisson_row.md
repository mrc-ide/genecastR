# Poisson arrival row for the empty state

Poisson arrival row for the empty state

## Usage

``` r
gc_poisson_row(N, lambda)
```

## Arguments

- N:

  Lattice size.

- lambda:

  Per-step Poisson mean.

## Value

A length `N+1` probability vector summing to exactly 1, the tail beyond
`N` folded onto the last cell.
