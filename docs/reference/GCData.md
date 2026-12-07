# Survey panel for the Wright-Fisher introduction model

Holds a panel of allele-frequency surveys, validated and mapped onto the
lattice the model runs on. Everything downstream – the likelihood, the
smoother, the projections – is written against this object, so the
validation here is the package's contract with its input.

## Time and the lattice

`M` is the number of lattice steps per unit of the `time` column – not
per survey interval, and not per year unless `time` is in years. A
survey at `time` sits at step `M * (time - t0)`, which must be a
positive whole number, so `M` has to be a multiple of whatever divides
the reporting interval: quarterly surveys in year units need `M`
divisible by four. Nothing requires the surveys to be equally spaced, or
the demes to share a calendar. `t0` must be strictly earlier than the
first survey, because the introduction time is supported on steps `1..T`
and step 0 is not reachable. The default `t0 = min(time) - 1` gives the
introduction a year of support before anything is observed.

## What is rejected, and why

- `n == 0`:

  Dropped with a message rather than an error: survey extracts routinely
  carry rows for a district-year that was not sampled, and they carry no
  information.

- non-integral steps:

  An error. Annual data at `M = 16` is fine; sub-annual data at small
  `M` is not, and silently rounding it would move observations in time.

- two surveys on one step:

  Reachable only with `snap = TRUE`, and then an error by default.
  Pooling them is often right, but it is a decision, so it needs
  `on_collision = "sum"`.

- duplicate `(deme, time)`:

  Always an error. This is a defect in the input, not a resolution
  question.

- a deme with no usable surveys:

  An error, naming it.

A deme whose surveys are all zero is kept: it is the informative case
for the question this package exists to answer.

## Public fields

- `surveys`:

  Validated surveys, one row per observation, with the lattice `step`,
  the observed frequency `f`, and Jeffreys 90% limits `lo` and `hi`
  precomputed for plotting.

- `demes`:

  Deme names, sorted.

- `M`:

  Lattice steps per unit time.

- `t0`:

  Origin of the model window; step 1 is `t0 + 1/M`.

- `T`:

  Number of lattice steps in the observation window.

- `cut`:

  Named vector, one entry per deme: the first step carrying a non-zero
  count, or `NA` where the deme was never positive. The introduction
  time is constrained to precede this.

## Active bindings

- `n_demes`:

  Number of demes.

- `n_surveys`:

  Number of surveys retained.

- `span`:

  Length of the observation window, measured in units of the `time`
  column. `M` divides that same unit, so `span = T / M` whatever the
  column holds – years, months, or anything else. The model never
  assumes years.

## Methods

### Public methods

- [`GCData$new()`](#method-GCData-initialize)

- [`GCData$deme_data()`](#method-GCData-deme_data)

- [`GCData$summary()`](#method-GCData-summary)

- [`GCData$print()`](#method-GCData-print)

- [`GCData$clone()`](#method-GCData-clone)

------------------------------------------------------------------------

### `GCData$new()`

Build a panel.

#### Usage

    GCData$new(
      surveys,
      M = 16,
      t0 = NULL,
      cols = c(deme = "deme", time = "time", x = "x", n = "n"),
      snap = FALSE,
      on_collision = c("error", "sum"),
      quiet = FALSE
    )

#### Arguments

- `surveys`:

  A data frame, one row per survey.

- `M`:

  Lattice steps per unit time. The published fits use 16.

- `t0`:

  Window origin; defaults to `min(time) - 1`.

- `cols`:

  Named character vector mapping the four required fields (`deme`,
  `time`, `x`, `n`) onto columns of `surveys`. A `Date` or `POSIXct`
  `time` column is converted to a decimal year, measured against each
  year's own length so that leap years are exact and the interval
  between two dates is the elapsed time; the conversion is reported
  unless `quiet`. Everything else is taken as a number on whatever scale
  it already uses.

- `snap`:

  `FALSE` (default) requires every survey to land exactly on a lattice
  step. `TRUE` rounds each survey to the nearest step and reports how
  far the worst one moved – the option for dated data, where exact
  alignment is not achievable at any practical `M`.

- `on_collision`:

  `"error"` (default) or `"sum"`, for two surveys landing on the same
  lattice step. Reachable only when `snap = TRUE`.

- `quiet`:

  Suppress the messages about dropped and moved rows.

------------------------------------------------------------------------

### `GCData$deme_data()`

Per-deme view, in the shape the compiled code consumes.

#### Usage

    GCData$deme_data()

#### Returns

A list with one element per deme, each a list of integer vectors `step`,
`x`, `n`, the scalar `cut` (`NA` where the deme was never positive) and
the deme's `name`.

------------------------------------------------------------------------

### `GCData$summary()`

One row per deme: survey counts and the first positive step.

#### Usage

    GCData$summary()

------------------------------------------------------------------------

### `GCData$print()`

Print a compact description.

#### Usage

    GCData$print(...)

#### Arguments

- `...`:

  Ignored.

------------------------------------------------------------------------

### `GCData$clone()`

The objects of this class are cloneable with this method.

#### Usage

    GCData$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
d <- gc_example_data()
#> 16 row(s) with n == 0 dropped (no information).
d
#> <GCData>
#>   demes    : 16 (Agago, Amolatar, Arua, ...)
#>   surveys  : 96 (42 non-zero)
#>   window   : 2015 to 2022   M = 16, T = 112 steps
#>   never positive: 2 deme(s) -- Jinja, Kanungu
head(d$surveys)
#>    deme time  x  n step          f          lo         hi
#> 1 Agago 2016  0 30   16 0.00000000 0.000000000 0.07967817
#> 2 Agago 2017  2 44   32 0.04545455 0.009564606 0.13791534
#> 3 Agago 2018  1 31   48 0.03225806 0.003502918 0.14103799
#> 4 Agago 2019 10 47   64 0.21276596 0.114978560 0.34467225
#> 5 Agago 2020 33 79   80 0.41772152 0.313538187 0.52781154
#> 6 Agago 2021  8 50   96 0.16000000 0.078667484 0.27932633
d$cut
#>     Agago  Amolatar      Arua     Hoima     Jinja   Kaabong   Kanungu Kapchorwa 
#>        32        32        96        80        NA        48        NA        96 
#>    Kasese   Katakwi    Koboko      Kole     Lamwo   Mubende    Rukiga    Tororo 
#>       112        48        80        16        16        32       112        96 
```
