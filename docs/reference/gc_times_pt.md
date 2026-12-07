# Introduction and establishment times, from sampled paths

Introduction and establishment times, from sampled paths

## Usage

``` r
gc_times_pt(
  Z,
  U,
  NU,
  M,
  T,
  demes,
  n_paths,
  joint = FALSE,
  founding = 0L,
  intro_t_p = -1,
  intro_t_haz = NULL
)
```

## Arguments

- Z:

  Matrix of log effective sizes, draws by demes.

- U, NU:

  Vectors of `u` and `nu`, one per draw.

- M:

  Lattice steps per unit time.

- T:

  Steps in the observation window.

- demes:

  Per-deme observations, as
  [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md)`$deme_data()`
  returns.

- n_paths:

  Paths drawn per deme per draw.

- joint:

  Also return the joint distribution of the two times.

- founding:

  `0` for a single copy at `t*`, `1` for a Poisson draw.

- intro_t_p:

  Per-step founding hazard; non-positive keeps the uniform prior. Under
  a geometric `t*` a path may still be un-founded at `T`, in which case
  it contributes to neither time and the rows of `pmf_tfirst` sum to
  less than one.

## Value

A list with `pmf_tfirst` and `pmf_test` (each `D x T`) and `p_alive`,
the probability the variant is still present at `T`. `pmf_test` sums to
one in a deme that was detected and to zero in one that was not, there
being no observed lineage to date. `p_alive` is reported alongside but
no longer conditions it. With `joint = TRUE`, a `T x T x D` array
`joint` holding `p(T_first = i, T_est = j)`. Every path carries both
times, so the pairing costs nothing beyond the storage; it is supported
on `j >= i` only, since the surviving excursion cannot start before the
variant first appears, and its diagonal is the probability that the
lineage present at `T` is the one that originally arrived.
