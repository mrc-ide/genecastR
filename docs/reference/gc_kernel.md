# Wright-Fisher transition kernel on the lattice

Wright-Fisher transition kernel on the lattice

## Usage

``` r
gc_kernel(N, alpha)
```

## Arguments

- N:

  Lattice size; the state space is `0..N`.

- alpha:

  Per-step selection coefficient.

## Value

An `(N+1) x (N+1)` row-stochastic matrix. Rows 0 and N are absorbing.
