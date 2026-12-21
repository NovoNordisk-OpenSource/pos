# Probability of Success for a negative binomial rate-ratio test

- `negbin_rr()` computes the Probability of Success (PoS) for negative
  binomial count outcomes, using a one-sided Wald z-test on the log-rate
  ratio.

- `negbin_rr_n()` finds the sample size in group 1 (`n1`) for a target
  PoS.

- `negbin_rr_sim()` is a Monte Carlo version in which any parameter may
  be a
  [`distributional`](https://pkg.mitchelloharawild.com/distributional/reference/distributional-package.html)
  or `RBesT::mix*()` object, and `effect` may also be a bayesmeta fit
  (see Simulation inputs).

## Usage

``` r
negbin_rr(
  effect,
  effect_sd,
  mean2,
  dispersion,
  n1,
  n2 = n1,
  direction,
  alpha = 0.025,
  null_value = 0,
  crit_value = null_value,
  plot = FALSE,
  invert = FALSE
)

negbin_rr_n(
  effect,
  effect_sd,
  mean2,
  dispersion,
  pos,
  n2 = NULL,
  direction,
  alpha = 0.025,
  null_value = 0,
  crit_value = null_value,
  interval = c(1, 10^6)
)

negbin_rr_sim(
  effect,
  mean2,
  dispersion,
  n1,
  n2 = n1,
  direction,
  alpha = 0.025,
  null_value = 0,
  crit_value = null_value,
  ndraws = 1e+05,
  output = c("pos", "draws"),
  plot = FALSE,
  invert = FALSE
)
```

## Arguments

- effect:

  Prior mean of the true log-rate ratio, `log(mean1/mean2)`.

- effect_sd:

  Prior standard deviation of the true log-rate ratio, i.e., the prior
  is `Normal(effect, effect_sd)`.

- mean2:

  Mean count per observation in group 2 (reference), i.e. rate x
  exposure time. The group 1 mean follows from `mean2` and `effect`.

- dispersion:

  Negative binomial overdispersion parameter \\\phi\\, so that
  \\\mathrm{Var}(Y) = \mu + \phi\mu^2\\. `dispersion = 0` is Poisson.
  This is \\\phi = 1/\theta\\, the reciprocal of \\\theta\\, which is
  called `size` in
  [`rnbinom()`](https://rdrr.io/r/stats/NegBinomial.html) and `theta` in
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) and
  `glmmTMB` (`nbinom2`). So if a fit reports `theta = 2`, use
  `dispersion = 0.5`. SAS `PROC GENMOD` reports \\\phi\\ directly (as
  "Dispersion").

- n1:

  Sample size in group 1.

- n2:

  Sample size in group 2.

  - `n2 = n1` is equal allocation (default).

  - `n2 != n1` is unequal allocation. E.g., `n2 = 0.5*n1` is 2:1
    allocation.

  - `n2 = Inf` is a one-sample test.

  - In `*_n()`, the default `NULL` is equal allocation. Pass a constant
    to fix group 2 (e.g. `Inf` for one-sample), or a function of `n1` to
    hold a ratio (e.g. `n2 = \(n1) n1/2` for 2:1).

- direction:

  Direction of success, i.e., which side of the success threshold counts
  as success: `"greater"` if higher estimates are better, `"less"` if
  lower estimates are better. There is no default, since this depends on
  the endpoint. `effect`, `null_value`, `crit_value`, and the
  correlations in
  [`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
  keep their sign regardless of `direction`.

- alpha:

  One-sided significance level. Defaults to `0.025` (one side of a
  two-sided 5% test, per ICH E9). Set `alpha = 1` to use `crit_value` as
  the only success criterion (no significance requirement).

- null_value:

  Null value for the log-rate ratio.

  - Default 0 (RR = 1) tests superiority.

  - Non-inferiority margin (on the log scale): e.g.,
    `null_value = log(1.25)`.

- crit_value:

  Relevance criterion (dual criterion): the observed log-rate ratio must
  be beyond this value in `direction`. Typically has the same sign as
  `effect`.

  - Default `null_value` means that significance is the only criterion.

  - E.g. with `direction = "less"`, `log(0.9)` requires an observed rate
    reduction \> 10% in addition to significance.

- plot:

  `FALSE` (default), `TRUE`, or a named list configuring the plot.
  Requires scalar inputs. The list may contain regular plot() arguments
  such as `main`, `xlab`, `ylab`, `xlim`, `ylim`, `yaxt`. Additional
  arguments control pos annotations:

  - `lines`: which reference lines to draw, among `"null_value"`,
    `"crit_alpha"` and `"crit_value"` (default: all). Named elements
    also relabel the line, e.g. `c(crit_value = "MCID")`. `NULL` draws
    none. A fixed success threshold is always drawn (dashed black). The
    criteria `crit_alpha` and `crit_value` are dashed and `null_value`
    is dotted. In `*_sim()`, when the success threshold varies across
    draws, success and failure overlap: the shading is split per draw,
    its edge is the success boundary, and each varying reference line is
    drawn as the curve it alone would split at. See the [plotting
    article](https://novonordisk-opensource.github.io/pos/articles/plotting.html)
    for how to read the plot.

  - `regions`: which region labels to write, among `"success"` and
    `"failure"` (default: both). Named elements replace the label word,
    e.g. `c(success = "Target met")`. `NULL` writes none. The shading is
    always drawn.

- invert:

  Logical. If `TRUE`, lack of statistical significance is success (i.e.
  `1 - PoS`). Requires `crit_value = null_value`. Mainly useful in
  [`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
  to get the probability of a specific outcome pattern, e.g. one unit
  succeeds while another fails. `plot = TRUE` also follows `invert`.

- pos:

  PoS to achieve, in (0, 1). With `effect_sd > 0`, PoS is capped as n
  grows (SE -\> 0), e.g. at \\\Phi((\delta - \max(\delta_0,
  c\_{\mathrm{value}}))/\sigma\_{\mathrm{eff}})\\ for
  `direction = "greater"`, where \\\delta_0\\ is `null_value`. PoS may
  also peak at a finite n and then fall towards the upper bound of
  `interval` (e.g. when `effect` is weaker than `crit_value`). The
  smallest n reaching `pos` is returned, and a `pos` above the peak
  gives an error.

- interval:

  Numeric vector of length 2 giving the search interval for n1. The
  returned n1 is not rounded.

- ndraws:

  Number of Monte Carlo draws.

- output:

  - `"pos"` (default) returns a scalar PoS.

  - `"draws"` returns a data frame with one row per draw (see Value).

## Value

- `negbin_rr()` returns the PoS as a numeric in 0-1, vectorized over
  numeric arguments (standard R recycling rules apply).

- `negbin_rr_n()` returns n1 (sample size in group 1).

- `negbin_rr_sim()` returns a scalar PoS (`output = "pos"`), or
  (`output = "draws"`) a data frame with `ndraws` rows: the drawn
  parameters (in argument order) plus

  - `se`: the standard error (SE) of the estimate given the drawn
    values.

  - `crit_alpha`: the significance criterion

  - `crit_value`: the drawn `crit_value`, i.e., relevance criterion.

  - `threshold`: the success threshold, i.e., the strictest of
    `crit_alpha` and `crit_value`.

  - `power`: power given the drawn values. Its mean is the PoS.

  - `estimate`: one simulated observed effect estimate,
    `effect + se * rnorm(1)`.

  - `success`: whether `estimate` is on the success side of `threshold`.
    Its mean is also the PoS, but with more Monte Carlo error than the
    mean of `power`.

## Details

`effect` is the log-rate ratio `log(mean1/mean2)`. Both `null_value` and
`crit_value` are on the same log scale, e.g. a non-inferiority margin of
RR = 1.25 is `null_value = log(1.25)`. `negbin_rr_sim()` additionally
allows non-normal priors and uncertainty in any parameter, and avoids
the plug-in bias of evaluating the standard error (SE) at the point
`effect` (relevant when `effect_sd` is large).

The closed-form solution can be inspected in `pos:::.negbin_rr`. In math
notation for `direction == "less"`: \$\$ \begin{array}{rcll} \mathrm{SE}
&=& \sqrt{\dfrac{1/\mu_1 + \phi}{n_1} + \dfrac{1/\mu_2 + \phi}{n_2}} &
\quad \text{Wald SE, } \mu_1 = \mu_2 e^{\delta} \\\[8pt\]
\sigma\_{\mathrm{pred}} &=& \sqrt{\sigma\_{\mathrm{eff}}^2 +
\mathrm{SE}^2} & \quad \text{predictive SD} \\ (\sigma\_{\mathrm{eff}} =
\text{effect\\sd}) \\\[4pt\] c\_\alpha &=& \delta_0 -
z\_{1-\alpha}\\\mathrm{SE} & \quad \text{significance criterion}
\\\[4pt\] c &=& \min\\\bigl(c\_\alpha,\\c\_{\mathrm{value}}\bigr) &
\quad \text{success threshold} \\\[4pt\] \mathrm{PoS} &=&
\Phi\\\left(\dfrac{c - \delta}{\sigma\_{\mathrm{pred}}}\right) & \quad
\Phi = \text{standard normal CDF} \end{array} \$\$

## Functions

- `negbin_rr_n()`: Minimum sample size for group 1 to achieve a target
  PoS.

- `negbin_rr_sim()`: Monte Carlo PoS; inputs may be distributions (see
  Simulation inputs).

## Simulation inputs

Any `negbin_rr_sim()` parameter may be a scalar or a distribution:

- A distributional object, e.g.
  `distributional::dist_normal(effect, effect_sd)`.

- An `RBesT::mix*()` object, e.g.
  [`RBesT::mixnorm()`](https://opensource.nibr.com/RBesT/reference/mixnorm.html),
  [`RBesT::mixbeta()`](https://opensource.nibr.com/RBesT/reference/mixbeta.html),
  or a meta-analytic-predictive (MAP) prior from
  [`RBesT::gMAP()`](https://opensource.nibr.com/RBesT/reference/gMAP.html).

- A bayesmeta fit as `effect`. The true effect is then sampled from the
  posterior predictive distribution for a new study. The fit must be on
  the scale of `effect` (e.g. log rate ratio for `negbin_rr_sim()`).

There is no `effect_sd`: encode uncertainty in the distribution instead.
See the [simulation
article](https://novonordisk-opensource.github.io/pos/articles/simulation.html).

## Small samples

The Wald z-test is a large-sample approximation. See the [validation
article](https://novonordisk-opensource.github.io/pos/articles/validation.html#small-samples)
for how it compares with exact tests in small samples.

## References

O'Hagan A, Stevens JW, Campbell MJ (2005). "Assurance in clinical trial
design." *Pharmaceutical Statistics*, **4**(3), 187–201.
[doi:10.1002/pst.175](https://doi.org/10.1002/pst.175)

Chuang-Stein C (2006). "Sample size and the probability of a successful
trial." *Pharmaceutical Statistics*, **5**(4), 305–309.
[doi:10.1002/pst.232](https://doi.org/10.1002/pst.232)

Roychoudhury S, Scheuer N, Neuenschwander B (2018). "Beyond p-values: a
phase II dual-criterion design with statistical significance and
clinical relevance." *Clinical Trials*, **15**(5), 452–461.
[doi:10.1177/1740774518770661](https://doi.org/10.1177/1740774518770661)

Ren S, Oakley JE (2014). "Assurance calculations for planning clinical
trials with time-to-event outcomes." *Statistics in Medicine*,
**33**(1), 31–45.
[doi:10.1002/sim.5916](https://doi.org/10.1002/sim.5916)

## See also

[`poisson_rr()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rr.md),
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)

## Examples

``` r
# PoS for a two-arm trial: 100 participants/arm, expected 1-0.7/1.2 = 42% rate reduction
pos::negbin_rr(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
               n1 = 100, direction = "less")
#> [1] 0.7013719

# With dual criterion: must also observe log-RR < log(0.9)
pos::negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5,
               n1 = 100, direction = "less", crit_value = log(0.9))
#> [1] 0.523852

# If a previous study had RR = 0.7, group 2 rate = 4 events/year, and trial duration = 0.5 years:
pos::negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 4 * 0.5, dispersion = 0.5,
               n1 = 100, direction = "less")
#> [1] 0.6028914

# Exactly matches PASSED (approach = 2) when effect_sd = 0
pos::negbin_rr(effect = log(1.9/2.5), effect_sd = 0, mean2 = 2.5, dispersion = 1/3,
               n1 = 100, direction = "less", alpha = 0.05)
#> [1] 0.7017824
if (requireNamespace("PASSED", quietly = TRUE)) {
  PASSED::power_NegativeBinomial(mu1 = 1.9, mu2 = 2.5, theta = 3,
    n1 = 100, n2 = 100, alternative = "one.sided", approach = 2)$power
}
#> [1] 0.7017824

# One-sample test: set n2 = Inf
pos::negbin_rr(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
               n1 = 100, n2 = Inf, direction = "less")
#> [1] 0.7901922

# "Greater" direction (test for an increased rate): positive effect with direction = "greater"
pos::negbin_rr(effect = log(1.3), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5,
               n1 = 100, direction = "greater")
#> [1] 0.4283613

# Plot the predictive distribution with success/failure shading
pos::negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5,
               n1 = 100, direction = "less", plot = TRUE)

#> [1] 0.523852
# Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
pos::negbin_rr_n(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
                 pos = 0.8, direction = "less")
#> [1] 181.8581

# Exactly matches PASSED (approach = 2) when effect_sd = 0
pos::negbin_rr_n(effect = log(1.9/2.5), effect_sd = 0, mean2 = 2.5, dispersion = 1/3,
                 pos = 0.8, direction = "less", alpha = 0.05)
#> [1] 130.7658
if (requireNamespace("PASSED", quietly = TRUE)) {
  PASSED::power_NegativeBinomial(mu1 = 1.9, mu2 = 2.5, theta = 3, power = 0.8,
    alternative = "one.sided", approach = 2)$N
}
#> [1] 130.7658

# One-sample: set n2 = Inf
pos::negbin_rr_n(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
                 pos = 0.8, n2 = Inf, direction = "less")
#> [1] 107.5219
library(distributional)
set.seed(42)

# Scalar inputs: equivalent to pos::negbin_rr(effect_sd = 0)
pos::negbin_rr_sim(effect = log(0.7), mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less")
#> [1] 0.5363238

# With distributional priors: should be close to the closed-form result
pos::negbin_rr_sim(effect = dist_normal(log(0.7), 0.3), mean2 = 1.2, dispersion = 0.5,
                   n1 = 100, direction = "less", ndraws = 1e5)
#> [1] 0.5125791
pos::negbin_rr(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
               n1 = 100, direction = "less")
#> [1] 0.5182346
```
