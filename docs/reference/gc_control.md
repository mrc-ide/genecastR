# Prior and sampler settings

Prior and sampler settings

## Usage

``` r
gc_control(
  tau = 1,
  founding = c("conditional", "one", "rate"),
  neff = c("shared", "hierarchical"),
  selection = c("shared", "hierarchical"),
  flow = c("shared", "hierarchical"),
  inflow = c("founding", "continuous"),
  intro_t = c("negbin", "geometric", "uniform"),
  intro_t_min = NULL,
  intro_t_mean = NULL,
  intro_t_learn = c("shape", "both", "none"),
  intro_t_shape = 1,
  intro_t_shape_rate = 1,
  intro_t_logmean_sd = 0.5,
  intro_t_rate = NULL,
  lntheta_bounds = c(-8, 3),
  u_bounds = c(-4, 4),
  nu_scale = 0.02,
  lognu_bounds = c(-14, 2),
  nu_init = NULL,
  mu_mean = log(15),
  mu_sd = 1.5,
  sigma2_shape = 2,
  sigma2_rate = 0.5,
  u_sigma_scale = 0.5,
  u_sigma_df = 1,
  nu_sigma_scale = 1,
  nu_sigma_df = 1,
  neff_bounds = c(2, 100),
  target = 0.3,
  step_z = 0.9,
  step_u = 0.25,
  step_nu = 0.6
)
```

## Arguments

- tau:

  Scale of the `N(0, tau^2)` prior on `u = log(1 + S)`. At `tau = 1`
  about 90% of the prior mass on `S` lies between a fifth and five
  times. Neutrality is an interior point with positive density, not a
  boundary.

- founding:

  What `t*` means. `"conditional"`, the default, makes it the arrival,
  with the founding size drawn from `Poisson(lambda)` conditioned on
  being non-zero – the same law that governs every later re-entry, so
  the first arrival is not a special case. `"one"` makes it the arrival
  with exactly one copy and the flow process governs only what follows.
  `"rate"` makes it the step from which the arrival rate turns positive:
  the deme joins the flow process at `t*` and its first actual arrival
  happens at or after it, drawn from the same `Poisson(lambda)` that
  governs every later re-entry. Under `"one"` and `"conditional"` the
  first presence time is `t*` identically; under `"rate"` it is not.
  `"conditional"` sits between them: `t*` is the arrival, as under
  `"one"`, but its size is `Poisson(lambda)` conditioned on being
  non-zero rather than forced to a single copy, so the founding event is
  drawn from the same law as every later re-entry.

- neff:

  `"shared"` (the default) fits a single effective size for the whole
  panel. `sigma` is then not a parameter and is reported as `NA`, and
  that single size is reported as `N_eff`, with its log as `log_N_eff`.
  `"hierarchical"` gives each deme its own instead, shrunk toward a
  common `mu` with spread `sigma`. The hierarchical prior on `sigma`
  cannot express complete sharing, so `"shared"` is the way to ask
  whether the demes differ at all. It is the default because deme sizes
  shrunk hard toward `mu` often buy barely one effective parameter
  between them;
  [`gc_waic_compare()`](https://mrc-ide.github.io/genecastR/reference/gc_waic_compare.md)
  will say whether yours buy more.

- selection:

  `"shared"` (the default) fits one growth advantage for the panel.
  `"hierarchical"` gives each deme its own, drawn from a learned
  `N(mu_u, sigma_u^2)`, so the demes shrink toward each other and can
  collapse back onto a single advantage. Both share the transform
  `alpha = exp(u/M) - 1`. Under the hierarchy the reported `u` and `S`
  are panel averages and the per-deme values are `u[deme]` and
  `S[deme]`.

- flow:

  `"shared"` (the default) fits one gene-flow rate for the panel.
  `"hierarchical"` gives each deme its own, with
  `log nu_d ~ N(mu_lognu, sigma_lognu^2)` and both hyperparameters
  learned, so the demes shrink toward each other and can collapse back
  onto a single rate. Use it when the demes plausibly differ in how much
  immigration they receive rather than in fitness – a deme that never
  received the marker is then explained by a low `nu_d` instead of
  forcing a negative advantage to resist an inflow it is not getting.
  Under the hierarchy the reported `nu` is the panel average rate and
  the per-deme values are `nu[deme]`.

  Note that `nu_d` and a per-deme advantage both act on one deme's
  trajectory, so combining this with `selection = "hierarchical"` leaves
  two parameters per deme pinned by roughly one feature of its data.
  Prefer one hierarchy or the other.

- inflow:

  `"founding"`, the default, lets immigration act only while a deme is
  empty, so an established lineage evolves by drift and selection alone.
  `"continuous"` applies the same per-step rate in every step, topping
  up an occupied deme as well as seeding an empty one, which creates a
  migration-selection-drift balance at an intermediate frequency. The
  two agree exactly at frequency zero.

- intro_t:

  Prior on the introduction time. `"negbin"`, the default, makes
  `t* = intro_t_min + NegBin(mean, shape)` in steps: a hard earliest
  date, then an overdispersed wait. `"geometric"` gives founding a
  constant hazard `theta` per unit time, so `P(t* > T)` is positive and
  learned: a deme can simply not have been reached yet. `"negbin"` with
  `shape = 1` and a learnt mean *is* the geometric, so the two nest.
  `"uniform"` spreads `t*` over the observation window instead, under
  which the deme is founded inside the record with probability one – a
  deme never seen positive must then have been reached and then hidden
  or extinguished, which is rarely what anyone means.

- intro_t_min, intro_t_mean:

  Earliest possible arrival, and the mean of `t*`, both in the units of
  the `time` column rather than in steps – which is what keeps the prior
  invariant to `M`. Each takes a single value for the whole panel, or a
  vector named by deme for per-deme prior knowledge, in which case it
  must name **every** deme.
  [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md) checks
  the names against the data and refuses an `intro_t_min` that falls
  before `t0` or after a deme's first non-zero survey.

  **Both are required** under the default `intro_t = "negbin"`. There is
  deliberately no default: the arrival time is the output of this model
  most likely to be quoted, and it is not identified from below by the
  data, so a fit must state the assumption rather than inherit one. The
  `"geometric"` and `"uniform"` priors do not use these bounds.

- intro_t_learn:

  What the data may move. `"shape"`, the default, holds the mean at what
  you asked for and learns the dispersion. `"both"` also learns a single
  mean for the panel, centred on `intro_t_mean` with spread
  `intro_t_logmean_sd`; per-deme means are a fixed statement of prior
  knowledge, so they are not learnt deme by deme. `"none"` freezes both,
  and `t*` then has no free parameters: `intro_t_shape` and
  `p_beyond_baseline` are settings rather than posteriors and are not
  reported among the draws.

- intro_t_shape:

  The negative binomial size: `Var = mu + mu^2/shape`, and the limit as
  `M` grows is a shifted `Gamma` of that shape. One is the geometric;
  above one the mode moves off `intro_t_min`. **Constrained to be at
  least one.** Below one the law collapses onto `intro_t_min` –
  `dnbinom(0; r, mu)` tends to one as `r` tends to zero – putting an
  atom at the bound whose size grows as the mean is brought closer to it
  and which, as a density, grows with `M`. That is the only part of this
  parameterisation that is not resolution-invariant, so it is excluded.
  Learnt unless `intro_t_learn = "none"`, in which case this is the
  value used.

- intro_t_shape_rate:

  Rate of the `Exponential` prior on `intro_t_shape - 1`, so the shape
  has prior mean `1 + 1/rate` and the geometric sits at the edge of the
  support.

- intro_t_logmean_sd:

  Spread of the lognormal prior on the mean, when it is learnt. Note
  that a fixed mean caps `P(t* > T)`: the shape alone cannot push
  arrival past the record if the mean says it arrived well inside it,
  and the map from shape to that tail is not monotone, so it is not a
  reparameterisation of it.

- intro_t_rate:

  Rate of the `Exponential` prior on `theta`. The default, `NULL`, uses
  the span of the observation window in units of the `time` column,
  which makes `P(founded within the record)` exactly `Uniform(0, 1)` –
  no opinion either way, which is the point of asking. The fit reports
  `theta` and, as a transform of it,
  `p_beyond_baseline = exp(-theta * years)`: the chance a deme with no
  data at all has not been reached. Per-deme posteriors, which use each
  deme's surveys, are a different quantity and live in
  `GCProjection$demes$p_intro_t_beyond`.

- lntheta_bounds:

  Hard bounds on `log(theta)`.

- u_bounds:

  Hard bounds on `u`, applied as a rejection.

- nu_scale:

  Scale of the `HalfNormal(nu_scale)` prior on the influx. No lower
  bound is needed: the likelihood goes to `-Inf` as `nu -> 0`, because
  with no imports an empty deme cannot produce a non-zero count.

- lognu_bounds:

  Hard bounds on `log(nu)`.

- nu_init:

  Starting value(s) for `nu`, recycled across chains. `NULL`, the
  default, uses dispersed starts over a fortyfold range. Supplying a
  single value inside a narrow `lognu_bounds` pins the flow rate, which
  is how a no-gene-flow fit is specified.

- mu_mean, mu_sd:

  Normal prior on the mean log effective size.

- sigma2_shape, sigma2_rate:

  Inverse-gamma prior on the between-deme variance. The default
  `InvGamma(2, 1/2)` puts `P(sigma < 0.2)` at `5e-5`, which keeps the
  centred hierarchy out of its funnel. It cannot express complete
  sharing, so it is the wrong prior if sharing is the question being
  asked.

- u_sigma_scale, u_sigma_df:

  Half-`t` prior on `sigma_u`, the spread of the per-deme growth
  advantages under `selection = "hierarchical"`. The default
  `u_sigma_df = 1` makes it a half-Cauchy of scale `u_sigma_scale`,
  whose **mode is at zero**: the hierarchy can collapse to a single
  shared advantage, so comparing the two is a question the prior has not
  already answered. An inverse-gamma on `sigma_u^2` cannot do this – its
  density vanishes at zero for any shape and rate – which is why this
  one is not `sigma2_shape`/`sigma2_rate`. Sampled by the Huang-Wand
  expansion, so both conditionals stay conjugate and the draw is exact.

- nu_sigma_scale, nu_sigma_df:

  Half-`t` prior on `sigma_lognu`, as `u_sigma_scale` and `u_sigma_df`
  are for `sigma_u`, and with the same mode at zero so the hierarchy can
  collapse. The scale defaults to 1 rather than 0.5 because importation
  plausibly varies by an order of magnitude between sites, where fitness
  usually does not.

- neff_bounds:

  Hard bounds on `N_eff`, applied **before** the likelihood is
  evaluated. They stop a wild proposal allocating a vast lattice, and
  the rejections they generate are the negative feedback that keeps
  step-size adaptation stable. Cost scales with the lattice, which is
  `M * N_eff`, so the ceiling also sets the worst case run time.

  Because it is a guard rather than a prior, a posterior that wants a
  larger size cannot say so: it banks up against the ceiling and reports
  a median that is partly the bound.
  [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md) warns
  when that happens, and the remedy is to raise the bound and check the
  estimate settles.

- target:

  Acceptance rate the warm-up adaptation aims at.

- step_z, step_u, step_nu:

  Starting random-walk scales.

## Value

A list of settings, for
[GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md).
