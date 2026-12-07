# genecastR: Introduction Time and Spread of Genetic Variants Under Wright-Fisher Dynamics

Fits a Wright-Fisher model with genic selection and recurrent gene flow
to panels of allele-frequency surveys, with optional per-deme
hierarchies over the growth advantage and the effective size, and
reports projected frequencies, presence and exceedance probabilities,
and posteriors over the introduction time and the founding time of the
lineage that was detected. The latent allele count is held on a lattice,
so the likelihood is evaluated exactly by a forward-backward pass with
no particle approximation, and the introduction time is marginalised
analytically.

## Pipeline

Three objects, in order. Each is documented on its own page.

- [GCData](https://mrc-ide.github.io/genecastR/reference/GCData.md):

  validates a survey panel onto the model's lattice. One row per survey:
  `deme`, `time`, `x`, `n`.

- [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md):

  runs blocked Metropolis-within-Gibbs against the **exact** likelihood.
  Because the likelihood is evaluated rather than estimated, this is
  ordinary Metropolis-within-Gibbs and not a pseudo-marginal scheme.

- [GCProjection](https://mrc-ide.github.io/genecastR/reference/GCProjection.md):

  smoothed curves, projections, presence and exceedance probabilities
  and the introduction times, as one row per deme and step. Built by
  [GCFit](https://mrc-ide.github.io/genecastR/reference/GCFit.md)`$project()`.

Plotting:
[gc_plot_frequency](https://mrc-ide.github.io/genecastR/reference/gc_plot_frequency.md),
[gc_plot_present](https://mrc-ide.github.io/genecastR/reference/gc_plot_present.md),
[gc_plot_exceed](https://mrc-ide.github.io/genecastR/reference/gc_plot_exceed.md),
[gc_plot_times](https://mrc-ide.github.io/genecastR/reference/gc_plot_times.md),
[gc_plot_joint](https://mrc-ide.github.io/genecastR/reference/gc_plot_joint.md),
[gc_plot_trace](https://mrc-ide.github.io/genecastR/reference/gc_plot_trace.md).

## The three introduction times

`t*` is the founding parameter, obtained analytically from a backward
row the likelihood already builds, so it carries no Monte-Carlo error.
`T_first` is the first step the variant is present, which under the
default founding law is identically `t*`. `T_est` is the start of the
excursion that produced the first detected count – walk back from the
first non-zero survey until the deme is empty – so it is bounded by that
detection and is undefined where there was none. It is a path
functional, needs sampled paths, and is the only expensive output. Their
joint distribution has the probability that the detected lineage is the
original arrival on its diagonal.

## Caveats worth reading first

`nu` is an arrival rate *conditional on the deme being empty*, not a
rate of gene flow. Under the default negative binomial law `t*` has mass
beyond the observation window – that is what `p_intro_t_beyond` reports
– and it is carried into the projection at the same hazard, so how fast
a never-detected deme is reached during the horizon is set by the
arrival prior rather than by the surveys; under `intro_t = "uniform"`
there is no support beyond the window at all and projected presence in
those demes is biased low. `nu` and `S` are shared across demes. Nothing
here corrects for the ascertainment that selects which demes enter a
panel.

## Author

**Maintainer**: Michael Whitehouse <michael.whitehouse@imperial.ac.uk>

Authors:

- Michael Whitehouse <michael.whitehouse@imperial.ac.uk>
