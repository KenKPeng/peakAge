# peakAge

Bayesian joint models for athlete performance trajectories and latent peak ages.
The package provides model fitting, posterior summaries, athlete-level estimates,
and trajectory plots.

## Installation

Install [CmdStanR and CmdStan](https://mc-stan.org/cmdstanr/) first:

```r
install.packages(
  "cmdstanr",
  repos = c("https://stan-dev.r-universe.dev", getOption("repos"))
)
cmdstanr::install_cmdstan()
```

Then install the package:

```r
install.packages("remotes")
remotes::install_github("KenKPeng/peakAge")
```

## Example

```r
library(peakAge)
source(system.file("examples", "example_data.R", package = "peakAge"))

fit <- fit_peakage(
  example_data,
  model = "joint",
  curve = "asymmetric",
  peak_formula = ~ event + cohort,
  p_formula = ~ event,
  left_formula = ~ event,
  right_formula = ~ 1,
  observation_formula = ~ indoor,
  peak_sd_group = "event",
  prior = list(
    beta_mean = list(alpha = c(0.8, 0), L = c(log(0.01), 0), R = log(0.01)),
    beta_sd = list(alpha = 0.2, L = 0.5, R = 0.5, tau = 0.1),
    delta_sd = 0.1,
    scale_sd = c(alpha = 0.15, L = 0.5, R = 0.5, tau = 0.1),
    residual_scale_sd = 0.15
  ),
  chains = 2,
  parallel_chains = 2,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = 24
)

summarise_peakage(fit)
athlete_estimates(fit, ids = c("A01", "A02"))
plot_athlete_curve(fit, example_data, athlete_id = "A01", band_type = "pred")
```

The joint model uses asymmetric quadratic trajectories, correlated athlete
effects, and two-piece Student-t errors with athlete-specific residual scales.
Athlete-level covariates belong in the component formulas; competition-level
covariates belong in `observation_formula`.

Gaussian models with symmetric or asymmetric trajectories are available with
`model = "baseline"`. See `?fit_peakage` for model options and prior settings.
