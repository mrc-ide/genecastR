# Package index

## Data

Reading a survey panel onto the model’s lattice.

- [`gc_data()`](https://mrc-ide.github.io/genecastR/reference/gc_data.md)
  : Build a survey panel
- [`GCData`](https://mrc-ide.github.io/genecastR/reference/GCData.md) :
  Survey panel for the Wright-Fisher introduction model
- [`gc_example_data()`](https://mrc-ide.github.io/genecastR/reference/gc_example_data.md)
  : The Ugandan C469Y panel
- [`gc_example_fit()`](https://mrc-ide.github.io/genecastR/reference/gc_example_fit.md)
  : The fitted Ugandan panel

## Fitting

Markov chain settings, and everything the model lets you choose.

- [`gc_run_mcmc()`](https://mrc-ide.github.io/genecastR/reference/gc_run_mcmc.md)
  : Fit the model
- [`gc_control()`](https://mrc-ide.github.io/genecastR/reference/gc_control.md)
  : Prior and sampler settings
- [`GCFit`](https://mrc-ide.github.io/genecastR/reference/GCFit.md) : A
  fitted Wright-Fisher introduction model

## Smoothing and projection

Frequencies at times you did not sample, carried forward past the last
survey, with presence, exceedance and the two arrival times.

- [`gc_get_posterior_prev()`](https://mrc-ide.github.io/genecastR/reference/gc_get_posterior_prev.md)
  : Posterior prevalence, smoothed and projected
- [`GCProjection`](https://mrc-ide.github.io/genecastR/reference/GCProjection.md)
  : Smoothed and projected quantities from a fit

## Reading the posterior

- [`gc_estimate_Bayesian()`](https://mrc-ide.github.io/genecastR/reference/gc_estimate_Bayesian.md)
  : Credible intervals on the fitted parameters
- [`gc_sample_mcmc()`](https://mrc-ide.github.io/genecastR/reference/gc_sample_mcmc.md)
  : Draw a sample of posterior parameter values
- [`gc_get_CIs()`](https://mrc-ide.github.io/genecastR/reference/gc_get_CIs.md)
  : Binomial intervals on the observed prevalence

## Plots

Each returns a ggplot, and each takes `demes` to show a single site.

- [`gc_plot_prev()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_prev.md)
  : Observed prevalence, with no model fitted
- [`gc_plot_prev_projection()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_prev_projection.md)
  : Fitted and projected prevalence over the observed surveys
- [`gc_plot_data()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_data.md)
  [`plot(`*`<GCData>`*`)`](https://mrc-ide.github.io/genecastR/reference/gc_plot_data.md)
  : Observed frequencies, with no model fitted
- [`gc_plot_frequency()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md)
  [`plot(`*`<GCProjection>`*`)`](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md)
  : Latent frequency with predictive bands
- [`gc_plot_present()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_present.md)
  : Presence probability
- [`gc_plot_exceed()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_exceed.md)
  : Exceedance probability
- [`gc_plot_times()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_times.md)
  : Introduction and establishment times
- [`gc_plot_joint()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_joint.md)
  : Joint posterior of the two introduction times
- [`gc_plot_trace()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_trace.md)
  [`plot(`*`<GCFit>`*`)`](https://mrc-ide.github.io/genecastR/reference/gc_plot_trace.md)
  : Trace plots for the shared parameters
- [`gc_plot_hist()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_hist.md)
  : Posterior histograms, by chain
- [`gc_plot_pairs()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_pairs.md)
  : Corner plot of the shared parameters
- [`gc_plot_mcmc_scatter()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_mcmc.md)
  [`gc_plot_mcmc_density()`](https://mrc-ide.github.io/genecastR/reference/gc_plot_mcmc.md)
  : Posterior scatter and density over the fitted parameters

## Model comparison

- [`gc_waic()`](https://mrc-ide.github.io/genecastR/reference/gc_waic.md)
  : Widely applicable information criterion
- [`gc_waic_compare()`](https://mrc-ide.github.io/genecastR/reference/gc_waic_compare.md)
  : Compare models by WAIC

## Model internals

The pieces the sampler is built from, exported so they can be tested and
checked against the reference implementation rather than for routine
use.

- [`gc_alpha()`](https://mrc-ide.github.io/genecastR/reference/gc_alpha.md)
  : Per-step selection coefficient from the per-unit-time log growth
  advantage
- [`gc_lambda()`](https://mrc-ide.github.io/genecastR/reference/gc_lambda.md)
  : Per-step Poisson mean from the per-unit-time influx frequency
- [`gc_nlat()`](https://mrc-ide.github.io/genecastR/reference/gc_nlat.md)
  : Lattice size from a log effective size
- [`gc_kernel()`](https://mrc-ide.github.io/genecastR/reference/gc_kernel.md)
  : Wright-Fisher transition kernel on the lattice
- [`gc_emission()`](https://mrc-ide.github.io/genecastR/reference/gc_emission.md)
  : Binomial emission over the lattice
- [`gc_poisson_row()`](https://mrc-ide.github.io/genecastR/reference/gc_poisson_row.md)
  : Poisson arrival row for the empty state
- [`gc_loglik_pt()`](https://mrc-ide.github.io/genecastR/reference/gc_loglik_pt.md)
  : Per-deme log-likelihood, introduction time marginalised
- [`gc_intro_t_pt()`](https://mrc-ide.github.io/genecastR/reference/gc_intro_t_pt.md)
  : Posterior over the introduction time, for one parameter draw
- [`gc_intro_t_negbin_logw()`](https://mrc-ide.github.io/genecastR/reference/gc_intro_t_negbin_logw.md)
  : Log-weights for a shifted negative binomial introduction time
- [`gc_project_pt()`](https://mrc-ide.github.io/genecastR/reference/gc_project_pt.md)
  : Smoothed and projected quantities, averaged over posterior draws
- [`gc_times_pt()`](https://mrc-ide.github.io/genecastR/reference/gc_times_pt.md)
  : Introduction and establishment times, from sampled paths
- [`gc_mwg_run()`](https://mrc-ide.github.io/genecastR/reference/gc_mwg_run.md)
  : Blocked Metropolis-within-Gibbs for the Poisson model with t\*
- [`gc_band_stats()`](https://mrc-ide.github.io/genecastR/reference/gc_band_stats.md)
  : Banded kernel statistics
- [`gc_toolchain()`](https://mrc-ide.github.io/genecastR/reference/gc_toolchain.md)
  : Report the compiled toolchain

## Package

- [`genecastR`](https://mrc-ide.github.io/genecastR/reference/genecastR-package.md)
  [`genecastR-package`](https://mrc-ide.github.io/genecastR/reference/genecastR-package.md)
  : genecastR: Introduction Time and Spread of Genetic Variants Under
  Wright-Fisher Dynamics
