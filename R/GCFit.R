## 0 = a single copy at t*, 1 = an unconditional Poisson draw there,
## 2 = a Poisson draw conditioned on being non-zero.
.founding_code <- function(x)
  switch(x, one = 0L, rate = 1L, conditional = 2L,
         stop("unknown founding law: ", x, call. = FALSE))

## Resolve the negative-binomial t* prior onto the lattice.  `intro_t_min` and
## `intro_t_mean` are given in the units of the `time` column, which is what
## keeps the prior invariant to `M`; everything the sampler sees is in steps.
## A scalar applies to every deme, a named vector names them.
.intro_t_setup <- function(control, data) {
  ## Both bounds are REQUIRED.  An arrival-time model whose prior nobody
  ## chose is the one result in this package most likely to be quoted as a
  ## finding, so there is no default to fall back on: a fit must state its
  ## assumption.  A scalar applies to every deme; a named vector must name
  ## every deme, because a partial vector would silently leave the rest on
  ## an unstated prior, which is the thing being prevented.
  per_deme <- function(v, what) {
    if (is.null(v))
      stop("`", what, "` is required: a fit must state when the variant ",
           "could have arrived.\nPass one value for the whole panel, e.g. ",
           "gc_control(intro_t_min = 2010, intro_t_mean = 2020), or a ",
           "vector naming every deme.", call. = FALSE)
    if (!is.numeric(v) || anyNA(v))
      stop("`", what, "` must be numeric and complete.", call. = FALSE)
    if (length(v) == 1L && is.null(names(v)))
      return(stats::setNames(rep(as.numeric(v), data$n_demes), data$demes))
    if (is.null(names(v)))
      stop("`", what, "` must be a single value or a vector named by deme.",
           call. = FALSE)
    bad <- setdiff(names(v), data$demes)
    if (length(bad))
      stop("`", what, "` names demes that are not in the data: ",
           paste(utils::head(bad, 5L), collapse = ", "), ".", call. = FALSE)
    miss <- setdiff(data$demes, names(v))
    if (length(miss))
      stop("`", what, "` is missing ", length(miss), " deme(s): ",
           paste(utils::head(miss, 5L), collapse = ", "),
           if (length(miss) > 5L) ", ..." else "",
           ".\nName every deme, or pass a single value for the panel.",
           call. = FALSE)
    stats::setNames(as.numeric(v[data$demes]), data$demes)
  }
  t0 <- data$t0
  tmin <- per_deme(control$intro_t_min, "intro_t_min")
  if (any(tmin < t0))
    stop("`intro_t_min` is before the window opens (t0 = ", format(t0),
         ") for: ", paste(names(tmin)[tmin < t0], collapse = ", "),
         ".
Widen the lead-in or move intro_t_min.", call. = FALSE)
  ## steps are 1..T with step t at time t0 + t/M, so t* >= tmin means
  ## t >= M * (tmin - t0); step 1 is the earliest the model allows
  tmin_step <- pmax(1L, as.integer(ceiling(data$M * (tmin - t0))))
  ## a hard lower bound cannot sit after the first non-zero count
  cut <- data$cut[data$demes]
  clash <- which(!is.na(cut) & tmin_step > cut)
  if (length(clash))
    stop("`intro_t_min` is after the first non-zero survey for: ",
         paste(sprintf("%s (t_min step %d, first count at step %d)",
                       data$demes[clash], tmin_step[clash], cut[clash]),
               collapse = "; "),
         ".
The prior and the data contradict each other there.",
         call. = FALSE)

  mean_t <- per_deme(control$intro_t_mean, "intro_t_mean")
  if (any(mean_t <= tmin))
    stop("`intro_t_mean` must be after `intro_t_min` for every deme.",
         call. = FALSE)
  mu_step <- data$M * (mean_t - tmin)

  scalar <- (length(unique(tmin_step)) == 1L &&
             length(unique(round(mu_step, 9))) == 1L)
  list(tmin_step = tmin_step, mu_step = mu_step,
       tmin_time = tmin, mean_time = mean_t,
       learn_mean = identical(control$intro_t_learn, "both"),
       learn_shape = !identical(control$intro_t_learn, "none"),
       panel_wide = scalar)
}

## t* log-weights, (n + 1) x D, for one (shape, mean) pair: the prior is
## nothing but these weights, so everything that changes the law on t*
## changes only this.
.intro_t_logw <- function(ts, n, shape, mu = NULL) {
  vapply(seq_along(ts$tmin_step), function(d)
    gc_intro_t_negbin_logw(n, ts$tmin_step[d],
                         if (is.null(mu)) ts$mu_step[d] else mu, shape),
    numeric(n + 1L))
}

## The hazard those weights imply, n x D.  Built out to T + H for the
## projection, because a time-varying law does not repeat its last value
## once the record ends.
.intro_t_haz <- function(ts, n, shape, mu = NULL) {
  lw <- .intro_t_logw(ts, n, shape, mu)
  apply(lw, 2L, function(v) {
    p <- exp(v)
    s <- rev(cumsum(rev(p)))
    h <- p[seq_len(n)] / s[seq_len(n)]
    h[!is.finite(h)] <- 0
    h
  })
}

## posterior::subset_draws() reads a bare name as the stem of an indexed
## family, so `u` also hands back every `u[deme]` and `N_eff` every
## `N_eff[deme]`.  Every selection in this package is of exact names, so
## anchor them and escape the index brackets.
.exact_draws <- function(draws, vars) {
  posterior::subset_draws(
    draws, variable = paste0("^", gsub("([][()])", "\\\\\\1", vars), "$"),
    regex = TRUE)
}

## What to call the panel-level effective size.  Under a hierarchy it is the
## exponential of the mean *log* size, so it describes a typical deme rather
## than any particular one, and `exp_mu` says exactly that.  With one shared
## size there is nothing to average over -- the column simply carries that
## size -- so `exp_mu` would be a name borrowed from a parameterisation the
## fit does not use.
.neff_var <- function(control)
  if (identical(control$neff, "shared")) "N_eff" else "exp_mu"
.lneff_var <- function(control)
  if (identical(control$neff, "shared")) "log_N_eff" else "mu"

#' Prior and sampler settings
#'
#' @param tau Scale of the `N(0, tau^2)` prior on `u = log(1 + S)`. At
#'   `tau = 1` about 90% of the prior mass on `S` lies between a fifth and
#'   five times. Neutrality is an interior point with positive density, not a
#'   boundary.
#' @param u_bounds Hard bounds on `u`, applied as a rejection.
#' @param nu_scale Scale of the `HalfNormal(nu_scale)` prior on the influx.
#'   No lower bound is needed: the likelihood goes to `-Inf` as `nu -> 0`,
#'   because with no imports an empty deme cannot produce a non-zero count.
#' @param lognu_bounds Hard bounds on `log(nu)`.
#' @param mu_mean,mu_sd Normal prior on the mean log effective size.
#' @param sigma2_shape,sigma2_rate Inverse-gamma prior on the between-deme
#'   variance. The default `InvGamma(2, 1/2)` puts `P(sigma < 0.2)` at
#'   `5e-5`, which keeps the centred hierarchy out of its funnel. It cannot
#'   express complete sharing, so it is the wrong prior if sharing is the
#'   question being asked.
#' @param u_sigma_scale,u_sigma_df Half-`t` prior on `sigma_u`, the spread of
#'   the per-deme growth advantages under `selection = "hierarchical"`. The
#'   default `u_sigma_df = 1` makes it a half-Cauchy of scale
#'   `u_sigma_scale`, whose **mode is at zero**: the hierarchy can collapse
#'   to a single shared advantage, so comparing the two is a question the
#'   prior has not already answered. An inverse-gamma on `sigma_u^2` cannot
#'   do this -- its density vanishes at zero for any shape and rate -- which
#'   is why this one is not `sigma2_shape`/`sigma2_rate`. Sampled by the
#'   Huang-Wand expansion, so both conditionals stay conjugate and the draw
#'   is exact.
#' @param intro_t_min,intro_t_mean Earliest possible arrival, and the mean of
#'   `t*`, both in the units of the `time` column rather than in steps --
#'   which is what keeps the prior invariant to `M`. Each takes a single
#'   value for the whole panel, or a vector named by deme for per-deme
#'   prior knowledge, in which case it must name **every** deme. [GCFit]
#'   checks the names against the data and refuses an `intro_t_min` that
#'   falls before `t0` or after a deme's first non-zero survey.
#'
#'   **Both are required** under the default `intro_t = "negbin"`. There is
#'   deliberately no default: the arrival time is the output of this model
#'   most likely to be quoted, and it is not identified from below by the
#'   data, so a fit must state the assumption rather than inherit one. The
#'   `"geometric"` and `"uniform"` priors do not use these bounds.
#' @param intro_t_learn What the data may move. `"shape"`, the default, holds
#'   the mean at what you asked for and learns the dispersion. `"both"` also
#'   learns a single mean for the panel, centred on `intro_t_mean` with spread
#'   `intro_t_logmean_sd`; per-deme means are a fixed statement of prior
#'   knowledge, so they are not learnt deme by deme. `"none"` freezes both,
#'   and `t*` then has no free parameters: `intro_t_shape` and
#'   `p_beyond_baseline` are settings rather than posteriors and are not
#'   reported among the draws.
#' @param intro_t_shape The negative binomial size: `Var = mu + mu^2/shape`,
#'   and the limit as `M` grows is a shifted `Gamma` of that shape. One is
#'   the geometric; above one the mode moves off `intro_t_min`. **Constrained
#'   to be at least one.** Below one the law collapses onto `intro_t_min` --
#'   `dnbinom(0; r, mu)` tends to one as `r` tends to zero -- putting an atom
#'   at the bound whose size grows as the mean is brought closer to it and
#'   which, as a density, grows with `M`. That is the only part of this
#'   parameterisation that is not resolution-invariant, so it is excluded.
#'   Learnt unless `intro_t_learn = "none"`, in which case this is the value
#'   used.
#' @param intro_t_shape_rate Rate of the `Exponential` prior on
#'   `intro_t_shape - 1`, so the shape has prior mean `1 + 1/rate` and the
#'   geometric sits at the edge of the support.
#' @param intro_t_logmean_sd Spread of the lognormal prior on the mean, when it
#'   is learnt. Note that a fixed mean caps `P(t* > T)`: the shape alone
#'   cannot push arrival past the record if the mean says it arrived well
#'   inside it, and the map from shape to that tail is not monotone, so it is
#'   not a reparameterisation of it.
#' @param neff_bounds Hard bounds on `N_eff`, applied **before** the
#'   likelihood is evaluated. They stop a wild proposal allocating a vast
#'   lattice, and the rejections they generate are the negative feedback that
#'   keeps step-size adaptation stable. Cost scales with the lattice, which
#'   is `M * N_eff`, so the ceiling also sets the worst case run time.
#'
#'   Because it is a guard rather than a prior, a posterior that wants a
#'   larger size cannot say so: it banks up against the ceiling and reports a
#'   median that is partly the bound. [GCFit] warns when that happens, and
#'   the remedy is to raise the bound and check the estimate settles.
#' @param founding What `t*` means. `"conditional"`, the default, makes it
#'   the arrival, with the founding size drawn from `Poisson(lambda)`
#'   conditioned on being non-zero -- the same law that governs every later
#'   re-entry, so the first arrival is not a special case. `"one"` makes it
#'   the arrival with exactly one copy and the flow process
#'   governs only what follows. `"rate"` makes it the step from which the
#'   arrival rate turns positive: the deme joins the flow process at `t*`
#'   and its first actual arrival happens at or after it, drawn from the
#'   same `Poisson(lambda)` that governs every later re-entry. Under
#'   `"one"` and `"conditional"` the first presence time is `t*`
#'   identically; under `"rate"` it is not. `"conditional"` sits between them: `t*` is the arrival, as
#'   under `"one"`, but its size is `Poisson(lambda)` conditioned on being
#'   non-zero rather than forced to a single copy, so the founding event is
#'   drawn from the same law as every later re-entry.
#' @param neff `"shared"` (the default) fits a single effective size for the
#'   whole panel. `sigma` is then not a parameter and is reported as `NA`,
#'   and that single size is reported as `N_eff`, with its log as
#'   `log_N_eff`. `"hierarchical"` gives each deme
#'   its own instead, shrunk toward a common `mu` with spread `sigma`. The
#'   hierarchical prior on `sigma` cannot express complete sharing, so
#'   `"shared"` is the way to ask whether the demes differ at all. It is the
#'   default because deme sizes shrunk hard toward `mu` often buy barely one
#'   effective parameter between them; `gc_waic_compare()` will say whether
#'   yours buy more.
#' @param selection `"shared"` (the default) fits one growth advantage for
#'   the panel. `"hierarchical"` gives each deme its own, drawn from a
#'   learned `N(mu_u, sigma_u^2)`, so the demes shrink toward each other and
#'   can collapse back onto a single advantage. Both share the transform
#'   `alpha = exp(u/M) - 1`. Under the hierarchy the reported `u` and `S` are
#'   panel averages and the per-deme values are `u[deme]` and `S[deme]`.
#' @param inflow `"founding"`, the default, lets immigration act only
#'   while a deme is empty, so an established lineage evolves by drift and
#'   selection alone. `"continuous"` applies the same per-step rate in
#'   every step, topping up an occupied deme as well as seeding an empty
#'   one, which creates a migration-selection-drift balance at an
#'   intermediate frequency. The two agree exactly at frequency zero.
#' @param flow `"shared"` (the default) fits one gene-flow rate for the
#'   panel. `"hierarchical"` gives each deme its own, with
#'   `log nu_d ~ N(mu_lognu, sigma_lognu^2)` and both hyperparameters
#'   learned, so the demes shrink toward each other and can collapse back
#'   onto a single rate. Use it when the demes plausibly differ in how much
#'   immigration they receive rather than in fitness -- a deme that never
#'   received the marker is then explained by a low `nu_d` instead of
#'   forcing a negative advantage to resist an inflow it is not getting.
#'   Under the hierarchy the reported `nu` is the panel average rate and
#'   the per-deme values are `nu[deme]`.
#'
#'   Note that `nu_d` and a per-deme advantage both act on one deme's
#'   trajectory, so combining this with `selection = "hierarchical"`
#'   leaves two parameters per deme pinned by roughly one feature of its
#'   data. Prefer one hierarchy or the other.
#' @param nu_sigma_scale,nu_sigma_df Half-`t` prior on `sigma_lognu`, as
#'   `u_sigma_scale` and `u_sigma_df` are for `sigma_u`, and with the same
#'   mode at zero so the hierarchy can collapse. The scale defaults to 1
#'   rather than 0.5 because importation plausibly varies by an order of
#'   magnitude between sites, where fitness usually does not.
#' @param intro_t Prior on the introduction time. `"negbin"`, the default,
#'   makes `t* = intro_t_min + NegBin(mean, shape)` in steps: a hard earliest
#'   date, then an overdispersed wait. `"geometric"`
#'   gives founding a constant hazard `theta` per unit time, so `P(t* > T)`
#'   is positive and learned: a deme can simply not have been reached yet.
#'   `"negbin"` with `shape = 1` and a learnt mean *is* the geometric, so the
#'   two nest.
#'   `"uniform"` spreads `t*` over the observation window instead, under
#'   which the deme is founded inside the record with probability one -- a
#'   deme never seen positive must then have been reached and then hidden or
#'   extinguished, which is rarely what anyone means.
#' @param intro_t_rate Rate of the `Exponential` prior on `theta`. The default,
#'   `NULL`, uses the span of the observation window in units of the `time`
#'   column, which makes
#'   `P(founded within the record)` exactly `Uniform(0, 1)` -- no opinion
#'   either way, which is the point of asking. The fit reports `theta` and,
#'   as a transform of it, `p_beyond_baseline = exp(-theta * years)`: the
#'   chance a deme with no data at all has not been reached. Per-deme
#'   posteriors, which use each deme's surveys, are a different quantity and
#'   live in `GCProjection$demes$p_intro_t_beyond`.
#' @param lntheta_bounds Hard bounds on `log(theta)`.
#' @param target Acceptance rate the warm-up adaptation aims at.
#' @param nu_init Starting value(s) for `nu`, recycled across chains.
#'   `NULL`, the default, uses dispersed starts over a fortyfold range.
#'   Supplying a single value inside a narrow `lognu_bounds` pins the
#'   flow rate, which is how a no-gene-flow fit is specified.
#' @param step_z,step_u,step_nu Starting random-walk scales.
#' @return A list of settings, for [GCFit].
#' @export
gc_control <- function(tau = 1,
                       founding = c("conditional", "one", "rate"),
                       neff = c("shared", "hierarchical"),
                       selection = c("shared", "hierarchical"),
                       flow = c("shared", "hierarchical"),
                       inflow = c("founding", "continuous"),
                       intro_t = c("negbin", "geometric", "uniform"),
                       intro_t_min = NULL, intro_t_mean = NULL,
                       intro_t_learn = c("shape", "both", "none"),
                       intro_t_shape = 1,
                       intro_t_shape_rate = 1, intro_t_logmean_sd = 0.5,
                       intro_t_rate = NULL, lntheta_bounds = c(-8, 3),
                       u_bounds = c(-4, 4),
                       nu_scale = 0.02,
                       lognu_bounds = c(-14, 2), nu_init = NULL,
                       mu_mean = log(15), mu_sd = 1.5,
                       sigma2_shape = 2, sigma2_rate = 0.5,
                       u_sigma_scale = 0.5, u_sigma_df = 1,
                       nu_sigma_scale = 1, nu_sigma_df = 1,
                       neff_bounds = c(2, 100),
                       target = 0.30,
                       step_z = 0.9, step_u = 0.25, step_nu = 0.6) {
  founding <- match.arg(founding)
  intro_t <- match.arg(intro_t)
  intro_t_learn <- match.arg(intro_t_learn)
  neff <- match.arg(neff)
  selection <- match.arg(selection)
  flow <- match.arg(flow)
  inflow <- match.arg(inflow)
  stopifnot(tau > 0, nu_scale > 0, mu_sd > 0, sigma2_shape > 0,
            u_sigma_scale > 0, u_sigma_df > 0,
            nu_sigma_scale > 0, nu_sigma_df > 0,
            intro_t_shape >= 1, intro_t_shape_rate > 0, intro_t_logmean_sd > 0,
            sigma2_rate > 0, target > 0, target < 1,
            length(u_bounds) == 2L, u_bounds[1L] < u_bounds[2L],
            length(neff_bounds) == 2L, neff_bounds[1L] >= 2,
            neff_bounds[1L] < neff_bounds[2L])
  list(tau = tau, u_bounds = u_bounds,
       nu_scale = nu_scale, lognu_bounds = lognu_bounds,
       nu_init = nu_init,
       mu_mean = mu_mean, mu_sd = mu_sd,
       sigma2_shape = sigma2_shape, sigma2_rate = sigma2_rate,
       u_sigma_scale = u_sigma_scale, u_sigma_df = u_sigma_df,
       neff_bounds = neff_bounds,
       founding = founding, neff = neff, selection = selection,
       flow = flow,
       inflow = inflow,
       intro_t = intro_t,
       intro_t_min = intro_t_min, intro_t_mean = intro_t_mean,
       intro_t_learn = intro_t_learn, intro_t_shape = intro_t_shape,
       intro_t_shape_rate = intro_t_shape_rate,
       intro_t_logmean_sd = intro_t_logmean_sd,
       intro_t_rate = intro_t_rate,
       nu_sigma_scale = nu_sigma_scale, nu_sigma_df = nu_sigma_df,
       lntheta_bounds = lntheta_bounds,
       target = target,
       step_z = step_z, step_u = step_u, step_nu = step_nu)
}

## `gc_control()` is user-facing, so it names its settings as its arguments do
## and keeps each pair of bounds in one vector.  The compiled sampler wants
## flat scalars under its own shorter names; that translation lives here, in
## one place, rather than leaking into what the user reads back off a fit.
.prior_list <- function(control, th_rate) {
  list(tau    = control$tau,
       u_lo   = control$u_bounds[1L],       u_hi   = control$u_bounds[2L],
       nu_s   = control$nu_scale,
       lnu_lo = control$lognu_bounds[1L],   lnu_hi = control$lognu_bounds[2L],
       mu0    = control$mu_mean,            s0     = control$mu_sd,
       ig_a   = control$sigma2_shape,       ig_b   = control$sigma2_rate,
       ne_lo  = control$neff_bounds[1L],    ne_hi  = control$neff_bounds[2L],
       u_sig  = control$u_sigma_scale,      u_df   = control$u_sigma_df,
       fl_sig = control$nu_sigma_scale,     fl_df  = control$nu_sigma_df,
       lth_lo = control$lntheta_bounds[1L], lth_hi = control$lntheta_bounds[2L],
       th_rate = th_rate)
}


#' A fitted Wright-Fisher introduction model
#'
#' Runs blocked Metropolis-within-Gibbs against the exact likelihood. Because
#' the likelihood is exact rather than estimated, this is ordinary
#' Metropolis-within-Gibbs and not a pseudo-marginal scheme: the acceptance
#' ratio uses the true value.
#'
#' Chains start dispersed on purpose, over a fortyfold range in the influx
#' and across the sign of `u`, so that the convergence diagnostic has
#' something to detect.
#'
#' @examples
#' \donttest{
#' d <- gc_example_data()
#' fit <- GCFit$new(d, chains = 2, iter = 400)
#' fit$summary()
#' }
#'
#' @export
GCFit <- R6::R6Class(
  "GCFit",
  public = list(

    #' @field data The [GCData] the model was fitted to.
    data = NULL,
    #' @field draws A `posterior::draws_array`: iterations x chains x
    #'   variables, warm-up already discarded.
    draws = NULL,
    #' @field control The settings used, from [gc_control].
    control = NULL,
    #' @field info Per-chain acceptance rates, final step sizes, guard
    #'   rejections and run time.
    info = NULL,

    #' @description Fit the model.
    #' @param data A [GCData].
    #' @param chains Number of chains.
    #' @param iter Sweeps per chain, warm-up included.
    #' @param warmup Warm-up sweeps; defaults to a third of `iter`. Step
    #'   sizes adapt only within these, and the draws are discarded.
    #' @param seed Base seed; chain `i` uses `seed + i`.
    #' @param control Settings from [gc_control].
    #' @param cores Chains to run at once. Chains are independent, so this
    #'   is the cheapest speedup available. The default of 1 is deliberate:
    #'   package checks must not take more than two cores, and a caller who
    #'   wants more should say so.
    #' @details The model window is derived, not supplied. Under the default
    #'   `intro_t = "negbin"` the panel is re-anchored so that step 1 falls on
    #'   the earliest arrival the prior allows -- `intro_t_min`, or the
    #'   smallest of them when it varies by deme -- and never later than the
    #'   first survey. There is nothing to tune: asking for an arrival as
    #'   early as 2010 *is* asking for a window that reaches back to 2010.
    #'   The window actually fitted is always `fit$data`.
    #' @param progress Per-chain progress reporting. `TRUE` prints about
    #'   twenty lines per chain, a single positive number sets the sweeps
    #'   between lines, and `FALSE` prints none; the default reports only in
    #'   an interactive session, so checks and knitted documents stay clean.
    #'   The lines are appended rather than rewritten in place and interleave
    #'   across chains, because forked chains share one output stream -- an
    #'   in-place bar would have them overwriting each other. `quiet`
    #'   overrides this. Note that output from forked workers does not reach
    #'   the console in some front ends, RStudio among them, and a socket
    #'   cluster (the Windows path) discards it entirely; `cores = 1` always
    #'   reports.
    #' @param quiet Suppress progress messages.
    initialize = function(data, chains = 4L, iter = 3000L, warmup = NULL,
                          seed = 1L, control = gc_control(), cores = 1L,
                          progress = interactive(), quiet = FALSE) {
      if (!inherits(data, "GCData")) stop("`data` must be a GCData", call. = FALSE)
      chains <- as.integer(chains); iter <- as.integer(iter)
      if (chains < 1L) stop("`chains` must be at least 1", call. = FALSE)
      if (iter < 10L) stop("`iter` must be at least 10", call. = FALSE)
      warmup <- if (is.null(warmup)) iter %/% 3L else as.integer(warmup)
      if (warmup < 0L || warmup >= iter)
        stop("`warmup` must be in [0, iter)", call. = FALSE)

      ## TRUE asks for roughly twenty lines a chain; a number is the sweeps
      ## between them.  Zero prints nothing, which is what `quiet` forces.
      ## Validated before `quiet` is applied: a malformed argument is an
      ## error whether or not the output would have been suppressed.
      refresh <- if (isTRUE(progress)) max(1L, iter %/% 20L)
        else if (isFALSE(progress) || is.null(progress)) 0L
        else if (is.numeric(progress) && length(progress) == 1L &&
                 is.finite(progress) && progress >= 1) as.integer(progress)
        else stop("`progress` must be TRUE, FALSE, or sweeps between lines.",
                  call. = FALSE)
      if (quiet) refresh <- 0L

      ## Anchor the window on the arrival prior.  This comes after every
      ## cheap scalar check, so a malformed `iter` or `progress` is reported
      ## as itself rather than from behind a complaint about the prior.
      if (identical(control$intro_t, "negbin"))
        data <- private$reanchor(data, control$intro_t_min, quiet)

      D <- data$n_demes
      dd <- data$deme_data()
      ## Exponential(years) on theta makes P(founded within the record)
      ## uniform, which is the honest default when the question is whether
      ## it has arrived at all.
      ## the window's span in whatever unit `time` is measured in; theta is
      ## a hazard per that same unit
      span <- data$span
      th_rate <- if (is.null(control$intro_t_rate)) span else control$intro_t_rate
      prior <- .prior_list(control, th_rate)
      geom <- identical(control$intro_t, "geometric")
      nb <- identical(control$intro_t, "negbin")
      ## start at the prior mean hazard, converted to a per-step probability
      intro_t_p0 <- if (geom) -expm1(-(1 / th_rate) / data$M) else -1
      ts <- if (nb) .intro_t_setup(control, data) else NULL

      ## dispersed starts: u across the sign, nu over a fortyfold range
      u0  <- rep_len(c(-0.5, 0.2, 0.6, 1.2), chains)
      nu0 <- if (is.null(control$nu_init))
               rep_len(c(0.0005, 0.002, 0.008, 0.02), chains)
             else rep_len(control$nu_init, chains)

      ## Seeding inside the worker, not outside it: a forked child inherits
      ## the parent's RNG stream, so a chain's draws must be fixed by its own
      ## seed if the fit is to be reproducible whatever `cores` is set to.
      one <- function(i) {
        set.seed(seed + i)
        gc_mwg_run(
          dd, M = data$M, T = data$T, n_iter = iter, warm = warmup,
          z0 = rep(control$mu_mean, D), u0 = u0[i], nu0 = nu0[i],
          step_z = control$step_z, step_u = control$step_u,
          step_nu = control$step_nu, prior = prior, target = control$target,
          founding = .founding_code(control$founding),
          intro_t_p = intro_t_p0,
          shared = identical(control$neff, "shared"),
          u_mode = switch(control$selection, shared = 0L, hierarchical = 1L),
          nu_mode = switch(control$flow, shared = 0L, hierarchical = 1L),
          inflow = if (identical(control$inflow, "continuous")) 1L else 0L,
          intro_t_negbin = nb,
          intro_t_tmin = if (nb) ts$tmin_step else integer(),
          intro_t_mu = if (nb) ts$mu_step else numeric(),
          intro_t_r0 = control$intro_t_shape,
          intro_t_shape_rate = control$intro_t_shape_rate,
          intro_t_learn_shape = isTRUE(nb && ts$learn_shape),
          intro_t_learn_mean = isTRUE(nb && ts$learn_mean),
          intro_t_mu0 = if (nb) ts$mu_step[1L] else 0,
          intro_t_logmu_sd = control$intro_t_logmean_sd,
          chain = i, refresh = refresh)
      }

      cores <- max(1L, min(as.integer(cores), chains))
      t0 <- proc.time()[["elapsed"]]
      if (cores > 1L && .Platform$OS.type == "unix") {
        if (!quiet) message("running ", chains, " chains on ", cores,
                            " cores ...")
        res <- parallel::mclapply(seq_len(chains), one, mc.cores = cores)
        bad <- vapply(res, inherits, logical(1L), "try-error")
        if (any(bad))
          stop("chain(s) ", paste(which(bad), collapse = ", "), " failed: ",
               conditionMessage(attr(res[[which(bad)[1L]]], "condition")),
               call. = FALSE)
      } else if (cores > 1L) {
        ## no fork on Windows, so ship the work to a socket cluster
        if (!quiet) message("running ", chains, " chains on ", cores,
                            " workers ...")
        cl <- parallel::makePSOCKcluster(cores)
        on.exit(parallel::stopCluster(cl), add = TRUE)
        parallel::clusterEvalQ(cl, requireNamespace("genecastR", quietly = TRUE))
        res <- parallel::parLapply(cl, seq_len(chains), one)
      } else {
        res <- vector("list", chains)
        for (i in seq_len(chains)) {
          if (!quiet) message("chain ", i, "/", chains, " ...")
          res[[i]] <- one(i)
        }
      }
      wall <- proc.time()[["elapsed"]] - t0

      keep <- (warmup + 1L):iter
      uh <- identical(control$selection, "hierarchical")
      fh <- identical(control$flow, "hierarchical")
      perd <- uh
      ## extras beyond the seven always-present scalars
      ## a frozen prior makes p_beyond a constant, which belongs in the
      ## control rather than among the draws
      nb_pb <- isTRUE(nb && ts$panel_wide &&
                      (ts$learn_shape || ts$learn_mean))
      ntx <- if (geom) 2L else if (nb)
        (as.integer(ts$learn_shape) + as.integer(ts$learn_mean) +
         as.integer(nb_pb)) else 0L
      nex <- 7L + ntx + (if (perd) 2L * D else 0L) + (if (uh) 2L else 0L) +
        (if (fh) D + 2L else 0L)
      arr <- array(NA_real_, dim = c(length(keep), chains, D + nex))
      for (i in seq_len(chains)) {
        m <- res[[i]]$draws[keep, , drop = FALSE]
        arr[, i, seq_len(D)] <- m[, seq_len(D)]      # z_d
        arr[, i, D + 1L] <- m[, D + 1L]              # u
        arr[, i, D + 2L] <- m[, D + 2L]              # mu
        arr[, i, D + 3L] <- m[, D + 3L]              # log sigma^2
        arr[, i, D + 4L] <- m[, D + 4L]              # nu
        arr[, i, D + 5L] <- expm1(m[, D + 1L])       # S
        arr[, i, D + 6L] <- exp(m[, D + 3L] / 2)     # sigma
        arr[, i, D + 7L] <- exp(m[, D + 2L])         # exp(mu)
        if (perd) {
          k <- 7L + ntx
          arr[, i, D + k + seq_len(D)] <- m[, D + 5L + seq_len(D)]
          arr[, i, D + k + D + seq_len(D)] <- expm1(m[, D + 5L + seq_len(D)])
          if (uh) {
            arr[, i, D + k + 2L * D + 1L] <- m[, 2L * D + 6L]   # mu_u
            arr[, i, D + k + 2L * D + 2L] <- m[, 2L * D + 7L]   # sigma_u
          }
        }
        if (nb) {
          j <- 7L
          if (ts$learn_shape) {
            j <- j + 1L
            arr[, i, D + j] <- m[, 2L * D + 8L]      # the shape
          }
          if (ts$learn_mean) {
            ## the mean of t* - t_min, in the units of the time column: the
            ## offset is single-valued even when t_min is not
            j <- j + 1L
            arr[, i, D + j] <- m[, 2L * D + 9L] / data$M
          }
          if (nb_pb) {
            mu_s <- if (ts$learn_mean) m[, 2L * D + 9L] else ts$mu_step[1L]
            sh_s <- if (ts$learn_shape) m[, 2L * D + 8L] else
              control$intro_t_shape
            arr[, i, D + j + 1L] <- stats::pnbinom(
              data$T - ts$tmin_step[1L], size = sh_s,
              mu = mu_s, lower.tail = FALSE)
          }
        }
        if (fh) {
          ## the per-deme rates and their two hyperparameters go last, so the
          ## slots the other branches claim are untouched
          k <- 7L + ntx + (if (perd) 2L * D else 0L) + (if (uh) 2L else 0L)
          arr[, i, D + k + seq_len(D)] <- m[, 2L * D + 9L + seq_len(D)]
          arr[, i, D + k + D + 1L] <- m[, 3L * D + 10L]   # mu_lognu
          arr[, i, D + k + D + 2L] <- m[, 3L * D + 11L]   # sigma_lognu
        }
        if (geom) {
          arr[, i, D + 8L] <- m[, D + 5L]            # theta, per unit time
          ## A deterministic transform of theta, like A of u: the chance a
          ## deme with NO data has not been reached within the record.  It
          ## is the baseline the per-deme posteriors in
          ## `GCProjection$demes$p_intro_t_beyond` update away from, and it
          ## carries no information theta does not.
          arr[, i, D + 9L] <- exp(-m[, D + 5L] * span)
        }
      }
      ## N_eff on the natural scale, not the sampled log scale: every
      ## reported quantity uses it, and the transformation is where sign
      ## errors live.
      arr[, , seq_len(D)] <- exp(arr[, , seq_len(D), drop = FALSE])
      dimnames(arr) <- list(NULL, NULL,
        c(paste0("N_eff[", data$demes, "]"),
          "u", .lneff_var(control), "log_sigma2", "nu", "S", "sigma",
          .neff_var(control),
          if (geom) c("theta", "p_beyond_baseline"),
          if (nb) c(if (ts$learn_shape) "intro_t_shape",
                    if (ts$learn_mean) "intro_t_mean_offset",
                    if (nb_pb) "p_beyond_baseline"),
          if (perd) c(paste0("u[", data$demes, "]"),
                      paste0("S[", data$demes, "]")),
          if (uh) c("mu_u", "sigma_u"),
          if (fh) c(paste0("nu[", data$demes, "]"),
                    "mu_lognu", "sigma_lognu")))

      self$data <- data
      self$control <- control
      self$draws <- posterior::as_draws_array(arr)
      self$info <- data.frame(
        chain = seq_len(chains),
        accept_z = vapply(res, function(r) r$accept[["z"]], numeric(1L)),
        accept_u = vapply(res, function(r) r$accept[["u"]], numeric(1L)),
        accept_nu = vapply(res, function(r) r$accept[["nu"]], numeric(1L)),
        accept_theta = vapply(res, function(r) r$accept[["theta"]],
                              numeric(1L)),
        accept_shape = vapply(res, function(r) r$accept[["shape"]],
                              numeric(1L)),
        accept_mean = vapply(res, function(r) r$accept[["mean"]],
                             numeric(1L)),
        step_z = vapply(res, function(r) r$steps[["z"]], numeric(1L)),
        step_u = vapply(res, function(r) r$steps[["u"]], numeric(1L)),
        step_nu = vapply(res, function(r) r$steps[["nu"]], numeric(1L)),
        step_theta = vapply(res, function(r) r$steps[["theta"]], numeric(1L)),
        step_shape = vapply(res, function(r) r$steps[["shape"]], numeric(1L)),
        step_mean = vapply(res, function(r) r$steps[["mean"]], numeric(1L)),
        guard_rejects = vapply(res, function(r) r$guard_rejects, numeric(1L)),
        row.names = NULL
      )
      attr(self$info, "wall") <- wall
      attr(self$info, "cores") <- cores
      attr(self$info, "iter") <- iter
      attr(self$info, "warmup") <- warmup
      private$warn_neff_bound()
      invisible(self)
    },

    #' @description Posterior summary with convergence diagnostics.
    #' @param vars Variable names; defaults to the shared parameters, each
    #'   on the scale it is reported on rather than the scale it is sampled
    #'   on. Pass `NULL` for every variable, `"mu"` and `"log_sigma2"`
    #'   included.
    #' @return A data frame, one row per variable, from the **posterior**
    #'   package -- split-Rhat and both effective sample sizes, not
    #'   hand-rolled.
    summary = function(vars = NULL) {
      if (is.null(vars)) {
        vars <- c("u", "S", "nu", .neff_var(self$control), "sigma")
        if (identical(self$control$selection, "hierarchical"))
          vars <- c(vars, "mu_u", "sigma_u")
        if (identical(self$control$flow, "hierarchical"))
          vars <- c(vars, "mu_lognu", "sigma_lognu")
        if (identical(self$control$neff, "shared"))
          vars <- setdiff(vars, "sigma")
        if (identical(self$control$intro_t, "geometric"))
          vars <- c(vars, "theta", "p_beyond_baseline")
        if (identical(self$control$intro_t, "negbin"))
          vars <- c(vars, intersect(c("intro_t_shape", "intro_t_mean_offset",
                                      "p_beyond_baseline"),
                                    posterior::variables(self$draws)))
      }
      if (!requireNamespace("posterior", quietly = TRUE))
        stop("the posterior package is needed for summaries", call. = FALSE)
      d <- if (is.null(vars)) self$draws else
        .exact_draws(self$draws, vars)
      as.data.frame(posterior::summarise_draws(d))
    },

    #' @description Smoothed curves, projections and the exceedance table.
    #'
    #' Memoised: a second call with the same arguments returns the stored
    #' object rather than recomputing it. That is why this class has
    #' reference semantics.
    #'
    #' @param horizon Time units to project beyond the last step.
    #' @param n_draws Posterior draws to average over.
    #' @param thresholds Frequencies at which to report exceedance.
    #' @param probs Quantile levels for the frequency columns.
    #' @param nbins Bins for the frequency density.
    #' @param n_paths Paths per deme per draw for `T_est`. Zero (the
    #'   default) skips the path sampler: `T_first` is analytic and costs
    #'   nothing, `T_est` is the only expensive output here.
    #' @return A [GCProjection].
    project = function(horizon = 3, n_draws = 120L,
                       thresholds = c(0.01, 0.05, 0.10),
                       probs = c(.025, .25, .5, .75, .975),
                       nbins = 250L, n_paths = 0L) {
      key <- paste(horizon, n_draws, nbins, n_paths,
                   paste(sort(thresholds), collapse = ","),
                   paste(sort(probs), collapse = ","), sep = "|")
      if (!is.null(private$.proj[[key]])) return(private$.proj[[key]])
      p <- GCProjection$new(self, horizon = horizon, n_draws = n_draws,
                            thresholds = thresholds, probs = probs,
                            nbins = nbins, n_paths = n_paths)
      private$.proj[[key]] <- p
      p
    },

    #' @description Drop everything memoised by `$project()`.
    clear_cache = function() {
      private$.proj <- list()
      invisible(self)
    },

    #' @description Posterior over the introduction time.
    #'
    #' Analytic, not sampled: each draw's contribution is a normalisation of
    #' the backward row the likelihood already sums, so this carries no
    #' Monte-Carlo error beyond the posterior draws themselves.
    #'
    #' @param n_draws Draws to average over, evenly spaced through the chains.
    #' @return A data frame with `deme`, `step`, `time` and `prob`, one row
    #'   per deme and step inside the record. Its `"p_beyond"` attribute
    #'   holds, per deme, the probability that `t*` postdates the record --
    #'   zero under the uniform prior, and zero for any deme ever seen
    #'   positive. `prob` and `p_beyond` together sum to one.
    intro_t = function(n_draws = 200L) {
      p <- private$par_draws(n_draws)
      D <- self$data$n_demes; T <- self$data$T
      acc <- matrix(0, D, T + 1L)
      for (i in seq_len(nrow(p$z))) {
        acc <- acc + gc_intro_t_pt(gc_nlat(p$z[i, ], self$data$M),
                                 gc_alpha(p$u[i], self$data$M),
                                 gc_lambda(p$nu[i], exp(p$z[i, ])),
                                 T, private$dd(),
                                 .founding_code(self$control$founding),
                                 p$tp[i],
                                 if (is.null(p$shape)) NULL else
                                   .intro_t_logw(p$tset, T, p$shape[i],
                                     if (is.null(p$mean_off)) NULL
                                     else p$mean_off[i]))
      }
      acc <- acc / nrow(p$z)
      beyond <- stats::setNames(acc[, T + 1L], self$data$demes)
      out <- data.frame(
        deme = rep(self$data$demes, times = T),
        step = rep(seq_len(T), each = D),
        time = rep(self$data$t0 + seq_len(T) / self$data$M, each = D),
        prob = as.vector(acc[, seq_len(T), drop = FALSE]),
        stringsAsFactors = FALSE
      )
      ## the rows cover t* inside the record; what is left over is the
      ## probability the variant had not reached the deme at all, which is
      ## zero under the uniform prior
      attr(out, "p_beyond") <- beyond
      out
    },

    #' @description Print a compact description.
    #' @param ... Ignored.
    print = function(...) {
      nd <- posterior::ndraws(self$draws)
      cat("<GCFit>  Poisson flow, t* ",
          switch(self$control$intro_t,
                 negbin = "t_min + negative binomial",
                 geometric = "geometric (may postdate the record)",
                 "uniform on the window"),
          "\n          (",
          switch(self$control$founding,
                 one = "t* = the arrival, one copy",
                 rate = "t* = onset of the arrival rate",
                 conditional = "t* = the first non-zero draw"),
          ")\n", sep = "")
      cat("  data    : ", self$data$n_demes, " demes, ",
          self$data$n_surveys, " surveys, M = ", self$data$M,
          ", T = ", self$data$T, "\n", sep = "")
      ## which quantities are shared and which are per-deme, since the
      ## reported `S` and `nu` mean different things in each case
      cat("  model   : S ", self$control$selection,
          ", N_eff ", self$control$neff,
          ", nu ", self$control$flow, "\n", sep = "")
      cat("  window  : ", format(self$data$t0), " to ",
          format(self$data$t0 + self$data$span), ", lead-in ",
          round(self$data$M * (min(self$data$surveys$time) - self$data$t0)),
          " steps\n", sep = "")
      cat("  chains  : ", posterior::nchains(self$draws), " x ",
          attr(self$info, "iter"), " (", attr(self$info, "warmup"),
          " warm-up), ", nd, " draws retained\n", sep = "")
      cat("  time    : ", sprintf("%.1f s", attr(self$info, "wall")),
          if (attr(self$info, "cores") > 1L)
            paste0(" on ", attr(self$info, "cores"), " cores") else "",
          "\n", sep = "")
      s <- self$summary()
      cat("\n")
      print(s[, c("variable", "median", "q5", "q95", "rhat", "ess_bulk")],
            row.names = FALSE, digits = 3)
      bad <- s$rhat > 1.05
      if (any(bad, na.rm = TRUE)) {
        cat("\n  Rhat above 1.05 for: ",
            paste(s$variable[bad], collapse = ", "),
            " -- run longer.\n", sep = "")
      }
      invisible(self)
    },

    #' @description Alias for `$project()`, named after the original
    #'   genecastR's `get_posterior_prev()`.
    #' @param horizon Years to project past the last survey.
    #' @param ... Passed to `$project()`.
    #' @return A [GCProjection].
    get_posterior_prev = function(horizon = 3, ...) {
      self$project(horizon = horizon, ...)
    },

    #' @description Credible intervals on the fitted parameters, named after
    #'   the original genecastR's `estimate_Bayesian()`.
    #' @param vars Parameters to report; the default is the growth advantage.
    #' @param probs Quantiles to return.
    #' @return A data frame, one row per parameter.
    estimate_Bayesian = function(vars = "S",
                                 probs = c(0.025, 0.5, 0.975)) {
      gc_estimate_Bayesian(self, vars = vars, probs = probs)
    },

    #' @description A sample of posterior parameter draws, named after the
    #'   original genecastR's `sample_mcmc()`.
    #' @param n_draws Number of draws to return.
    #' @param vars Parameters to return; `NULL` for all.
    #' @return A data frame with one row per draw.
    sample_mcmc = function(n_draws = 100L, vars = NULL) {
      gc_sample_mcmc(self, n_draws = n_draws, vars = vars)
    },

    #' @description The observed surveys, with no model over them.
    #' @param demes Sites to show; `NULL` for all.
    #' @param ... Passed to [gc_plot_data()].
    #' @return A ggplot.
    plot_prev = function(demes = NULL, ...) {
      gc_plot_data(self, demes = demes, ...)
    },

    #' @description The fitted and projected frequency over the surveys.
    #' @param horizon Years to project past the last survey.
    #' @param demes Sites to show; `NULL` for all.
    #' @param ... Passed to [gc_plot_frequency()].
    #' @return A ggplot.
    plot_prev_projection = function(horizon = 3, demes = NULL, ...) {
      gc_plot_prev_projection(self, horizon = horizon, demes = demes, ...)
    }
  ),

  private = list(
    .proj = list(),
    ## Anchor the window on the earliest arrival the prior allows.
    ##
    ## The shift is a whole number of STEPS back from the first survey, not
    ## an arbitrary time: `M * (time - t0)` has to be a whole number for
    ## every survey, so moving t0 by anything other than a multiple of 1/M
    ## would throw the panel off the lattice.  The ceiling of the required
    ## lead-in puts t0 at or just before `intro_t_min`, which is what makes
    ## step 1 the earliest arrival the prior allows.  Note that `T` is
    ## rounded up to a whole number of time units, so an extra step here
    ## would cost a whole extra unit of window: the lead-in is exactly as
    ## long as it has to be.
    reanchor = function(data, intro_t_min, quiet) {
      if (is.null(intro_t_min))
        stop("`intro_t_min` is required: a fit must state when the variant ",
             "could have arrived.\nPass one value for the whole panel, e.g. ",
             "gc_control(intro_t_min = 2010, intro_t_mean = 2020), or a ",
             "vector naming every deme.", call. = FALSE)
      if (!is.numeric(intro_t_min) || !length(intro_t_min) ||
          anyNA(intro_t_min) || any(!is.finite(intro_t_min)))
        stop("`intro_t_min` must be numeric, finite and complete.",
             call. = FALSE)
      t_first <- min(data$surveys$time)
      need <- data$M * (t_first - min(intro_t_min))
      lead_in <- max(1L, as.integer(ceiling(need)))
      origin <- t_first - lead_in / data$M
      if (!quiet && !isTRUE(all.equal(origin, data$t0))) {
        message("window anchored on intro_t_min = ", format(min(intro_t_min)),
                ": t0 moved from ", format(data$t0), " to ", format(origin),
                " (", lead_in, " steps before the first survey).")
      }
      if (isTRUE(all.equal(origin, data$t0))) return(data)
      GCData$new(data$surveys, M = data$M, t0 = origin, quiet = TRUE)
    },
    ## `neff_bounds` is a hard guard, not a prior: proposals outside it are
    ## rejected, so a posterior that wants a larger effective size cannot say
    ## so -- it just banks up against the ceiling and reports a median that
    ## is really the bound. That is invisible in the summary table, which is
    ## why it is said out loud here. The test is on the upper tail rather
    ## than on the median, because the banking shows there first.
    warn_neff_bound = function() {
      hi <- self$control$neff_bounds[2L]
      m <- try(posterior::as_draws_matrix(self$draws), silent = TRUE)
      if (inherits(m, "try-error")) return(invisible(NULL))
      cn <- grep("^N_eff", colnames(m), value = TRUE)
      if (!length(cn)) return(invisible(NULL))
      ne <- as.numeric(as.matrix(m[, cn, drop = FALSE]))
      ne <- ne[is.finite(ne)]
      if (!length(ne)) return(invisible(NULL))
      q95 <- stats::quantile(ne, 0.95, names = FALSE)
      at <- mean(ne >= 0.99 * hi)
      if (q95 >= 0.9 * hi || at >= 0.01) {
        warning("N_eff is pressing against the upper bound of ", hi,
                ": its 95th percentile is ", signif(q95, 3), " and ",
                format(round(100 * at, 1), nsmall = 1),
                "% of draws sit within 1% of the bound.\n",
                "The bound is a hard guard, so the posterior cannot report ",
                "a larger size and this median is partly the bound itself. ",
                "Refit with a wider one, e.g. gc_control(neff_bounds = c(2, ",
                signif(4 * hi, 2), ")), and check the estimate settles.",
                call. = FALSE)
      }
      invisible(NULL)
    },
    dd = function() {
      if (is.null(private$.dd)) private$.dd <- self$data$deme_data()
      private$.dd
    },
    .dd = NULL,
    par_draws = function(n_draws) {
      m <- posterior::as_draws_matrix(self$draws)
      idx <- unique(round(seq(1, nrow(m), length.out = n_draws)))
      D <- self$data$n_demes
      geom <- identical(self$control$intro_t, "geometric")
      nb <- identical(self$control$intro_t, "negbin")
      tset <- if (nb) .intro_t_setup(self$control, self$data) else NULL
      list(z  = log(m[idx, seq_len(D), drop = FALSE]),
           u  = as.numeric(m[idx, "u"]),
           nu = as.numeric(m[idx, "nu"]),
           ## each draw's own hazard: collapsing these to the median first
           ## is not the same average, and disagreed with GCProjection
           tp = if (geom) -expm1(-as.numeric(m[idx, "theta"]) / self$data$M)
                else rep(-1, length(idx)),
           tset = tset,
           shape = if (nb) as.numeric(m[idx, "intro_t_shape"]) else NULL,
           mean_off = if (nb && tset$learn_mean)
             as.numeric(m[idx, "intro_t_mean_offset"]) * self$data$M else NULL)
    }
  )
)

## `GCFit$new()` is R6's constructor and cannot be renamed, so the
## original genecastR's verb is attached to the generator alongside it.
## Both forms build the same object.
GCFit$run_mcmc <- function(...) GCFit$new(...)
