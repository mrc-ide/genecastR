# Report the compiled toolchain

Report the compiled toolchain

## Usage

``` r
gc_toolchain()
```

## Value

A list with `openmp` (logical), `max_threads` (integer, 1 when OpenMP is
absent) and `cxx_standard` (the `__cplusplus` macro).
