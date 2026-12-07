# The Ugandan C469Y panel

Sixteen Ugandan districts surveyed annually from 2016 to 2022 for the
PfKelch13 C469Y artemisinin-resistance marker. The raw extract carries
rows for district-years that were not sampled; those have `n == 0` and
are dropped on construction, leaving 96 surveys.

## Usage

``` r
gc_example_data(M = 16, ...)
```

## Arguments

- M:

  Lattice steps per year.

- ...:

  Passed to
  [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md)'s
  constructor.

## Value

A [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md)
object.
