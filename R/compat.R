## A functional layer over the R6 classes, named after the original
## genecastR so that analysis code and tutorials written in that idiom read
## the same way here. Every function below is a thin wrapper: the R6 objects
## remain the implementation and the low-level `gc_*` interface is unchanged,
## so nothing here can drift from the behaviour it delegates to.
##
## One semantic difference is worth stating once rather than hiding behind an
## argument alias. The original package took `burnin` and `samples` as the
## two phases of a chain; `GCFit` takes `iter` as the TOTAL and `warmup` as
## the part discarded. So the original's `burnin = 1e2, samples = 1e3`
## becomes `warmup = 100, iter = 1100`. These arguments are deliberately not
## aliased, since silently reinterpreting a chain length is exactly the kind
## of thing that produces a wrong answer without an error.

#' Build a survey panel
#'
#' A functional alias for `GCData$new()`, so a script can be written entirely
#' in functions. The panel is the same [GCData] either way, and
#' [gc_example_data()] returns one built this way from the shipped data.
#'
#' @param surveys A data frame, one row per survey.
#' @param M Lattice steps per unit time. The published fits use 16.
#' @param cols Named character vector mapping the four required fields
#'   (`deme`, `time`, `x`, `n`) onto columns of `surveys`.
#' @param ... Passed to `GCData$new()`: `t0`, `snap`, `on_collision` and
#'   `quiet`. `t0` rarely needs setting, since [GCFit] anchors the window on
#'   `intro_t_min` when it fits.
#' @return A [GCData].
#' @seealso [gc_run_mcmc()], [gc_plot_prev()], [gc_get_CIs()]
#' @examples
#' gc_data(data.frame(district   = rep(c("a", "b"), each = 3),
#'                    year       = rep(2016:2018, 2),
#'                    n_positive = c(0L, 1L, 3L, 0L, 0L, 1L),
#'                    n_tested   = rep(30L, 6)),
#'         M = 4,
#'         cols = c(deme = "district", time = "year",
#'                  x = "n_positive", n = "n_tested"))
#' @export
gc_data <- function(surveys, M = 16,
                    cols = c(deme = "deme", time = "time",
                             x = "x", n = "n"), ...) {
  GCData$new(surveys, M = M, cols = cols, ...)
}

#' Fit the model
#'
#' A functional alias for `GCFit$new()`, for code written in the style of the
#' original genecastR. The fitted object is the same [GCFit] either way.
#'
#' Note that `iter` is the total chain length and `warmup` the part
#' discarded, so the original package's `burnin = 100, samples = 1000` is
#' `warmup = 100, iter = 1100` here.
#'
#' @param data A [GCData], from [GCData]`$new()` or [gc_example_data()].
#' @param ... Passed to `GCFit$new()`: `chains`, `iter`, `warmup`, `seed`,
#'   `control`, `cores`, `progress`, `quiet`.
#' @return A [GCFit].
#' @seealso [gc_get_posterior_prev()], [gc_estimate_Bayesian()]
#' @examples
#' \donttest{
#' d <- gc_example_data(M = 16)
#' fit <- gc_run_mcmc(d, chains = 2, iter = 400, warmup = 200)
#' }
#' @export
gc_run_mcmc <- function(data, ...) GCFit$new(data, ...)

#' Posterior prevalence, smoothed and projected
#'
#' A functional alias for `fit$project()`. Returns the [GCProjection]
#' itself; its `$curves` element is the one-row-per-site-and-step data frame
#' that corresponds to the original package's `df_post`.
#'
#' @param fit A [GCFit].
#' @param horizon Years to project past the last survey.
#' @param ... Passed to `fit$project()`: `n_draws`, `thresholds`, `probs`,
#'   `nbins`, `n_paths`.
#' @return A [GCProjection].
#' @seealso [gc_plot_prev_projection()]
#' @export
gc_get_posterior_prev <- function(fit, horizon = 3, ...) {
  if (!inherits(fit, "GCFit")) stop("`fit` must be a GCFit.", call. = FALSE)
  fit$project(horizon = horizon, ...)
}

#' Credible intervals on the fitted parameters
#'
#' A functional alias in the style of the original package's
#' `estimate_Bayesian()`, which reported quantiles of the selection
#' coefficient. Here any parameter may be asked for, and the default is the
#' growth advantage `S`.
#'
#' @param fit A [GCFit].
#' @param vars Parameters to report. The default is `"S"`; `NULL` gives
#'   everything `fit$summary()` reports.
#' @param probs Quantiles to return.
#' @return A data frame, one row per parameter, with a column per quantile
#'   named in the original package's style (`Q2.5`, `Q50`, `Q97.5`).
#' @examples
#' gc_estimate_Bayesian(gc_example_fit()$fit)
#' @export
gc_estimate_Bayesian <- function(fit, vars = "S",
                                 probs = c(0.025, 0.5, 0.975)) {
  if (!inherits(fit, "GCFit")) stop("`fit` must be a GCFit.", call. = FALSE)
  if (!(is.numeric(probs) && length(probs) &&
        all(probs > 0 & probs < 1)))
    stop("`probs` must be probabilities strictly inside (0, 1).",
         call. = FALSE)
  m <- posterior::as_draws_matrix(fit$draws)
  if (is.null(vars)) vars <- fit$summary()$variable
  bad <- setdiff(vars, colnames(m))
  if (length(bad))
    stop("no such parameter(s): ", paste(bad, collapse = ", "),
         call. = FALSE)
  q <- vapply(vars, function(v)
    stats::quantile(as.numeric(m[, v]), probs, names = FALSE),
    numeric(length(probs)))
  out <- as.data.frame(t(matrix(q, nrow = length(probs))))
  names(out) <- paste0("Q", formatC(probs * 100, format = "g"))
  cbind(variable = vars, out, stringsAsFactors = FALSE)
}

#' Draw a sample of posterior parameter values
#'
#' A functional alias in the style of the original package's `sample_mcmc()`,
#' which returned a set of draws to feed forward into prediction. Here the
#' projection marginalises over the posterior for you, so this is mainly for
#' bespoke downstream calculations.
#'
#' @param fit A [GCFit].
#' @param n_draws Number of draws to return, taken evenly spaced through the
#'   retained iterations so the sample spans all chains.
#' @param vars Parameters to return; `NULL` for all of them.
#' @return A data frame with `n_draws` rows and one column per parameter.
#' @examples
#' head(gc_sample_mcmc(gc_example_fit()$fit, n_draws = 5))
#' @export
gc_sample_mcmc <- function(fit, n_draws = 100L, vars = NULL) {
  if (!inherits(fit, "GCFit")) stop("`fit` must be a GCFit.", call. = FALSE)
  n_draws <- as.integer(n_draws)
  if (!(length(n_draws) == 1L && is.finite(n_draws) && n_draws >= 1L))
    stop("`n_draws` must be a positive whole number.", call. = FALSE)
  m <- posterior::as_draws_matrix(fit$draws)
  if (!is.null(vars)) {
    bad <- setdiff(vars, colnames(m))
    if (length(bad))
      stop("no such parameter(s): ", paste(bad, collapse = ", "),
           call. = FALSE)
    m <- m[, vars, drop = FALSE]
  }
  N <- nrow(m)
  idx <- if (n_draws >= N) seq_len(N) else
    unique(round(seq(1, N, length.out = n_draws)))
  as.data.frame(as.matrix(m[idx, , drop = FALSE]))
}

#' Binomial intervals on the observed prevalence
#'
#' A functional alias in the style of the original package's `get_CIs()`.
#' Intervals are Jeffreys (beta) intervals, which behave sensibly when a
#' survey returns no positives.
#'
#' At the default `level`, this reproduces the `lo` and `hi` columns carried
#' on `data$surveys` and the interval [gc_plot_prev()] draws. Both are 95%.
#'
#' @param x A [GCData], or a [GCFit] whose data is used.
#' @param level Interval level.
#' @return A data frame of the surveys with `f`, `lo` and `hi` columns.
#' @examples
#' head(gc_get_CIs(gc_example_data(M = 16)))
#' @export
gc_get_CIs <- function(x, level = 0.95) {
  d <- if (inherits(x, "GCFit")) x$data else x
  if (!inherits(d, "GCData"))
    stop("`x` must be a GCData or a GCFit.", call. = FALSE)
  if (!(length(level) == 1L && is.finite(level) &&
        level > 0 && level < 1))
    stop("`level` must be a single probability inside (0, 1).",
         call. = FALSE)
  s <- d$surveys[, c("deme", "time", "x", "n")]
  s$f <- s$x / s$n
  s[c("lo", "hi")] <- .surv_ci(s$x, s$n, level)
  s
}

#' Observed prevalence, with no model fitted
#'
#' A functional alias for [gc_plot_data()], matching the original package's
#' `plot_prev()`. Pass `demes` to show a single site.
#'
#' @param x A [GCData], or a [GCFit] whose data is used.
#' @param demes Sites to show; `NULL` for all.
#' @param ... Passed to [gc_plot_data()]: `order`, `ncol`, `lines`.
#' @return A ggplot.
#' @seealso [gc_plot_prev_projection()] for the same plot with the fitted and
#'   projected frequency over it.
#' @examples
#' \donttest{
#' d <- gc_example_data(M = 16)
#' gc_plot_prev(d, demes = "Agago")
#' }
#' @export
gc_plot_prev <- function(x, demes = NULL, ...) {
  gc_plot_data(x, demes = demes, ...)
}

#' Fitted and projected prevalence over the observed surveys
#'
#' A functional alias for [gc_plot_frequency()], matching the original
#' package's `plot_prev(df_post = , df_data = )`. The surveys are drawn as
#' points with intervals and the model's smoothed and projected frequency
#' over them.
#'
#' Accepts either a [GCFit], in which case the projection is computed (and
#' cached on the fit, so repeating the call is free), or a [GCProjection]
#' already in hand. `horizon` applies only in the first case; passing it with
#' a projection is an error rather than a silent no-op, since it would
#' otherwise look as though the horizon had changed.
#'
#' @param x A [GCFit] or a [GCProjection].
#' @param horizon Years to project past the last survey. Only when `x` is a
#'   [GCFit].
#' @param demes Sites to show; `NULL` for all.
#' @param ... Passed to [gc_plot_frequency()]: `inner`, `present`, `order`,
#'   `ncol`.
#' @return A ggplot.
#' @examples
#' \donttest{
#' fit <- gc_example_fit()$fit
#' gc_plot_prev_projection(fit, horizon = 3, demes = "Agago")
#' }
#' @export
gc_plot_prev_projection <- function(x, horizon = 3, demes = NULL, ...) {
  dots <- list(...)
  proj_args <- intersect(names(dots),
                         c("n_draws", "thresholds", "probs", "nbins",
                           "n_paths"))
  if (inherits(x, "GCProjection")) {
    if (!missing(horizon))
      stop("`horizon` is set when the projection is built; `x` is already ",
           "a GCProjection. Pass a GCFit to choose a horizon, or drop ",
           "`horizon`.", call. = FALSE)
    if (length(proj_args))
      stop("`", paste(proj_args, collapse = "`, `"), "` ",
           if (length(proj_args) > 1L) "are" else "is",
           " set when the projection is built, not when it is plotted.",
           call. = FALSE)
    pr <- x
  } else if (inherits(x, "GCFit")) {
    pr <- do.call(x$project, c(list(horizon = horizon), dots[proj_args]))
    dots[proj_args] <- NULL
  } else {
    stop("`x` must be a GCFit or a GCProjection.", call. = FALSE)
  }
  do.call(gc_plot_frequency, c(list(pr, demes = demes), dots))
}

#' Posterior scatter and density over the fitted parameters
#'
#' Functional aliases for [gc_plot_pairs()] and [gc_plot_hist()], matching
#' the original package's `plot_mcmc_scatter()` and `plot_mcmc_density()`.
#'
#' @param fit A [GCFit].
#' @param ... Passed to the underlying plot: `vars` and `n` for the scatter,
#'   `vars`, `bins`, `alpha`, `linewidth` and `ncol` for the density.
#' @return A ggplot.
#' @name gc_plot_mcmc
#' @examples
#' \donttest{
#' fit <- gc_example_fit()$fit
#' gc_plot_mcmc_density(fit, vars = "S")
#' }
NULL

#' @rdname gc_plot_mcmc
#' @export
gc_plot_mcmc_scatter <- function(fit, ...) gc_plot_pairs(fit, ...)

#' @rdname gc_plot_mcmc
#' @export
gc_plot_mcmc_density <- function(fit, ...) gc_plot_hist(fit, ...)
