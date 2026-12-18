
<!-- README.md is generated from README.Rmd. Please edit that file and render with:
     rmarkdown::render("README.Rmd", output_format = "github_document") -->

# Probability of Success Across Outcomes, Priors, and Criteria

<!-- badges: start -->

[![R-CMD-check](https://github.com/NovoNordisk-OpenSource/pos/actions/workflows/check_and_co.yaml/badge.svg?branch=main)](https://github.com/NovoNordisk-OpenSource/pos/actions/workflows/check_and_co.yaml)
[![Codecov](https://codecov.io/gh/NovoNordisk-OpenSource/pos/branch/main/graph/badge.svg)](https://app.codecov.io/gh/NovoNordisk-OpenSource/pos)
[![CRAN
status](https://img.shields.io/cran/v/pos)](https://CRAN.R-project.org/package=pos)
<!-- badges: end -->

This R package computes Probability of Success (PoS) for one-sample or
two-sample tests across statistical families and effect measures. PoS
(also called assurance) is the general method that encompasses
**classical power**, **expected power**, **average power**, and
**Bayesian predictive power** as special cases. The {pos} package:

- Integrates over uncertainty about the true effect. Set the prior SD to
  zero (`effect_sd = 0`) to recover classical power. [Read
  more](https://novonordisk-opensource.github.io/pos/articles/success.html#power-assurance-and-pos).
- Flexible success criteria: statistical significance (default), a
  relevance criterion, or both. [Read
  more](https://novonordisk-opensource.github.io/pos/articles/success.html).
- Joint PoS across correlated true effects, endpoints, and studies.
  [Read
  more](https://novonordisk-opensource.github.io/pos/articles/joint.html).
- Simple and copy-paste friendly closed-form solutions for transparency.
  Write e.g. `pos:::.normal_diff` or `pos:::.negbin_rr` to see them.
  [Read
  more](https://novonordisk-opensource.github.io/pos/articles/mathematics.html).
- For greater flexibility and accuracy, `*_sim()` functions accept
  arbitrary priors on all parameters and compute PoS via Monte Carlo
  integration over the priors. This avoids the plug-in standard error
  (SE) approximation for binomial, negative binomial, and Poisson
  outcomes. [Read
  more](https://novonordisk-opensource.github.io/pos/articles/simulation.html).
- Extensive test suite, including validation against trusted external
  packages: `RBesT`, `pwr`, `PASSED`, `pwrss`, `rpact`. [Read
  more](https://novonordisk-opensource.github.io/pos/articles/validation.html).

Install the released version from CRAN:

``` r
install.packages("pos")
```

Or the development version from GitHub:

``` r
remotes::install_github("NovoNordisk-OpenSource/pos")
```

## Basic usage: closed-form

Closed-form PoS for a one-sided two-sample normal (mean difference)
test, which can also represent a contrast in ANCOVA. Because
`crit_value` is not specified, success is statistical significance.

``` r
pos::normal_diff(
  effect = 2, effect_sd = 1,  # Normal(2, 1) prior on true effect
  resid_sd = 3, # Residual SD
  n1 = 100,     # n1=n2=100. Set n2 for unequal sample size. Set n2=Inf for one-sample.
  direction = "greater",  # Higher estimates are better
  plot = TRUE   # Show plot
)
#> [1] 0.8589587
```

![](man/figures/README-normal_plot-1.png)<!-- -->

There is around 86% probability of statistical significance, which is
the strictest criterion in this case (the `crit_alpha` line in the
plot). The plot shows the predictive distribution, i.e., the
distribution of observed mean differences across infinitely many
hypothetical studies. It is colored according to the success threshold,
i.e., the strictest of the criteria (`crit_alpha` for significance and
`crit_value` for relevance).

We can explicitly set the success criteria. And because the functions
are vectorized, scanning scenarios is easy (`effect_sd` below).
Extending the example above:

``` r
effect_sd = seq(0, 2, by = 0.1)
pos_by_sd = pos::normal_diff(
  # Prediction settings
  effect = 2, effect_sd = effect_sd, # Normal(2, effect_sd) prior on true effect
  resid_sd = 3,                      # Residual SD
  n1 = 100,                          # n1=n2=100. Set n2 for unequal sample size. Set n2=Inf for one-sample.

  # Success settings
  crit_value = 0,      # Relevance criterion (see also `direction`)
  null_value = 0,      # (Default) Null value for statistical significance
  alpha = 0.025,       # (Default) One side of a two-sided 5% test (ICH E9)
  direction = "greater"  # Direction of success
)

# Plot
plot(pos_by_sd ~ effect_sd, type = "l"); grid()
abline(v = 1, lty = 2)  # From first example above
```

![](man/figures/README-effect_sd_scan-1.png)<!-- -->

When `effect_sd = 0` (left side of plot) and `crit_value = 0`, PoS
reduces to classical power. The plot shows how much classical power
overstates the probability of success when the true effect is uncertain.

## Basic usage: joint Probability of Success

[`pos::joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.html)
and
[`pos::joint_sim()`](https://novonordisk-opensource.github.io/pos/reference/joint.html)
compute the probability that *all* success criteria are met, across
correlated endpoints and studies. For example, two replicate trials of
the design above:

``` r
trial = list(fn = pos::normal_diff, effect = 2, effect_sd = 1, resid_sd = 3, n1 = 100, direction = "greater")
trials = list(
  study_a = list(primary = trial), 
  study_b = list(primary = trial)
)
pos::joint(trials, cor_study = 0.7)  # Correlated true effects between trials
#> [1] 0.7791527
```

See [Joint
PoS](https://novonordisk-opensource.github.io/pos/articles/joint.html)
for multiple endpoints, safety criteria, and development programs.

## Basic usage: simulation

Each closed-form function has a `*_sim()` variant which uses Monte Carlo
simulation to allow a wide set of priors on all parameters and less bias
for binomial, negative binomial, and Poisson outcomes. Under the hood,
[`pos::normal_diff_sim()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.html)
draws from the input distribution and computes power for each draw
([`pos::normal_diff(..., effect_sd=0)`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.html)).
The mean across draws is the PoS.

Let's try an equivalent to the closed-form PoS above, adding uncertainty
on the residual SD and on recruitment:

``` r
library(distributional)
set.seed(42)

# Regular PoS
pos::normal_diff_sim(
  effect = dist_normal(2, 1),  # As closed-form above
  resid_sd = 3,
  n1 = 100,
  direction = "greater"
)
#> [1] 0.8571598

# Multiple uncertainties
pos::normal_diff_sim(
  effect = dist_normal(2, 1),           # As closed-form above
  resid_sd = dist_lognormal(log(3), 0.2),  # Uncertain residual SD
  n1 = dist_uniform(80, 120),           # Uncertain recruitment
  direction = "greater",
  plot = TRUE
)
#> [1] 0.8499501
```

![](man/figures/README-unnamed-chunk-4-1.png)<!-- -->

The plot reads like the closed-form one, with one difference: the
uncertain residual SD and sample size make the significance criterion
(`crit_alpha`) vary between draws, from roughly 0.5 to 1.3. In that
band, success and failure overlap: an estimate of 1.0 is significant in
some draws but not in others. The green area is still the PoS, and the
dashed `crit_alpha` curve is the success boundary. See
[Plotting](https://novonordisk-opensource.github.io/pos/articles/plotting.html)
for details.

All `*_sim()` functions accept
[`distributional`](https://pkg.mitchelloharawild.com/distributional/)
objects, [`RBesT`](https://opensource.nibr.com/RBesT/)`::mix*()`
objects, and fitted
[`bayesmeta`](https://cran.r-project.org/package=bayesmeta) models.
Return the draws using `output = "draws"`. See [Simulation and
priors](https://novonordisk-opensource.github.io/pos/articles/simulation.html).

## Supported families and effect measures

| Family | Effect measures |
|----|----|
| [Normal](https://novonordisk-opensource.github.io/pos/articles/continuous.html) | Mean difference ([`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.html)) |
| [Binomial](https://novonordisk-opensource.github.io/pos/articles/binary.html) | Odds ratio ([`binom_or()`](https://novonordisk-opensource.github.io/pos/reference/binom_or.html)), risk ratio ([`binom_rr()`](https://novonordisk-opensource.github.io/pos/reference/binom_rr.html)), risk difference ([`binom_rd()`](https://novonordisk-opensource.github.io/pos/reference/binom_rd.html)) |
| [Negative binomial](https://novonordisk-opensource.github.io/pos/articles/count.html) | Rate ratio ([`negbin_rr()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.html)), rate difference ([`negbin_rd()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rd.html)) |
| [Poisson](https://novonordisk-opensource.github.io/pos/articles/count.html) | Rate ratio ([`poisson_rr()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rr.html)), rate difference ([`poisson_rd()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rd.html)) |
| [Survival](https://novonordisk-opensource.github.io/pos/articles/survival.html) | Hazard ratio ([`surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.html)) |
| [Joint](https://novonordisk-opensource.github.io/pos/articles/joint.html) | Any combination of the above ([`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.html)) |

Each function has a `_sim()` variant for simulation, and all but
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.html)
have a `_n()` variant for sample size. All closed-form functions are
vectorized over numeric arguments. Set `n2 = Inf` (`events2 = Inf`) for
one-sample tests.

## Read more

See in-depth articles on how to use {pos} for:

- **Outcome types:**
  [Continuous](https://novonordisk-opensource.github.io/pos/articles/continuous.html)
  ·
  [Binary](https://novonordisk-opensource.github.io/pos/articles/binary.html)
  ·
  [Count](https://novonordisk-opensource.github.io/pos/articles/count.html)
  ·
  [Time-to-event](https://novonordisk-opensource.github.io/pos/articles/survival.html)

- **Applications:** [Sample
  size](https://novonordisk-opensource.github.io/pos/articles/sample-size.html)
  ·
  [Utility](https://novonordisk-opensource.github.io/pos/articles/utility.html)

- **General use:** [Defining
  success](https://novonordisk-opensource.github.io/pos/articles/success.html)
  · [Simulation and
  priors](https://novonordisk-opensource.github.io/pos/articles/simulation.html)
  · [Joint
  PoS](https://novonordisk-opensource.github.io/pos/articles/joint.html)
  ·
  [Plotting](https://novonordisk-opensource.github.io/pos/articles/plotting.html)

- **Theory:** [Mathematics and special
  cases](https://novonordisk-opensource.github.io/pos/articles/mathematics.html)
  · [Validation against other
  packages](https://novonordisk-opensource.github.io/pos/articles/validation.html)

## Philosophy and limitations

All functions assume that the estimate is normally distributed (Wald) on
the Wald scale, given the true effect. This enables closed-form
solutions, including the multivariate one in
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.html).
This is a good approximation in most cases but [becomes inaccurate for
small sample
sizes](https://novonordisk-opensource.github.io/pos/articles/validation.html).

The closed-form functions are kept close to the math rather than
maximally accurate, so they remain transparent and easy to copy into
other software. See
[Mathematics](https://novonordisk-opensource.github.io/pos/articles/mathematics.html)
for derivations. This also means that for more complex models, {pos}
simplifications may impose too much inaccuracy.

All functions are one-sided in a single `direction` (`"greater"` or
`"less"`), which embodies the direction of success. See [Defining
success](https://novonordisk-opensource.github.io/pos/articles/success.html).

## Contributing

See the [contributing
guide](https://github.com/NovoNordisk-OpenSource/pos/blob/main/.github/CONTRIBUTING.md).
Contributions are most welcome.

## References

O'Hagan A, Stevens JW, Campbell MJ (2005). "Assurance in clinical trial
design." *Pharmaceutical Statistics*, **4**(3), 187–201.
[doi:10.1002/pst.175](https://doi.org/10.1002/pst.175)

> Foundational paper deriving the closed-form PoS formula
> $`\Phi\!\left((\delta - c)/\sqrt{\sigma_{\text{eff}}^2 + \text{SE}^2}\right)`$
> with a normal prior on the true effect. Mathematical backbone of all
> `*()` and `*_sim()` functions.

Chuang-Stein C (2006). "Sample size and the probability of a successful
trial." *Pharmaceutical Statistics*, **5**(4), 305–309.
[doi:10.1002/pst.232](https://doi.org/10.1002/pst.232)

> Complements O'Hagan et al. (2005) under the name "average success
> probability"; directly motivates the `*_n()` functions that find the
> sample size for a target PoS.

Roychoudhury S, Scheuer N, Neuenschwander B (2018). "Beyond p-values: a
phase II dual-criterion design with statistical significance and
clinical relevance." *Clinical Trials*, **15**(5), 452–461.
[doi:10.1177/1740774518770661](https://doi.org/10.1177/1740774518770661)

> Derives the dual-criterion success threshold
> $`c = \max(c_\alpha,\, c_{\text{value}})`$, the stricter of the
> significance criterion
> $`c_\alpha = \delta_0 + z_{1-\alpha}\,\text{SE}`$ and the relevance
> criterion $`c_{\text{value}}`$ (`crit_value`).

Ren S, Oakley JE (2014). "Assurance calculations for planning clinical
trials with time-to-event outcomes." *Statistics in Medicine*,
**33**(1), 31–45.
[doi:10.1002/sim.5916](https://doi.org/10.1002/sim.5916)

> Extends PoS to survival endpoints and develops the Monte Carlo
> approximation of the PoS integral — the approach used by all `*_sim()`
> functions.

Schoenfeld DA (1983). "Sample-size formula for the proportional-hazards
regression model." *Biometrics*, **39**(2), 499–503.
[doi:10.2307/2531021](https://doi.org/10.2307/2531021)

> The log-rank/Cox SE formula $`\text{SE} = 1/\sqrt{d\,\pi(1-\pi)}`$,
> which
> [`surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.html)
> reproduces when events are split by the randomization ratio.
