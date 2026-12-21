# Probability of Success for a survival hazard-ratio test

**Unlike every other family in this package, sample size is given as
events (`events1`, `events2`), not observations**: the variance depends
only on the number of events, so planning on events avoids assumptions
on accrual, follow-up and dropout.

## Usage

``` r
surv_hr(
  effect,
  effect_sd,
  events1,
  events2 = events1,
  direction,
  alpha = 0.025,
  null_value = 0,
  crit_value = null_value,
  plot = FALSE,
  invert = FALSE
)

surv_hr_n(
  effect,
  effect_sd,
  pos,
  events2 = NULL,
  direction,
  alpha = 0.025,
  null_value = 0,
  crit_value = null_value,
  interval = c(1, 10^6)
)

surv_hr_sim(
  effect,
  events1,
  events2 = events1,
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

  Prior mean of the true log-hazard ratio, `log(HR)`.

- effect_sd:

  Prior standard deviation of the true log-hazard ratio, i.e., the prior
  is `Normal(effect, effect_sd)`.

- events1:

  Expected number of events in group 1 (**not** observations).

- events2:

  Expected number of events in group 2 (**not** observations).

  - `events2 = events1` (default) reproduces Schoenfeld for 1:1
    allocation. For other ratios, split total events by the allocation
    ratio (see Details).

  - `events2 = Inf` is a one-sample test (group 2 has a known hazard).

  - In `surv_hr_n()`, the default `NULL` mirrors `events1`. Pass a
    constant to fix group 2, or a function of `events1` to hold a split
    (e.g. `events2 = \(e1) e1/2`).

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

  Null value for the log-HR.

  - Default 0 (HR = 1) tests superiority.

  - Non-inferiority margin (on the log scale): e.g.,
    `null_value = log(1.25)`.

- crit_value:

  Relevance criterion (dual criterion): the observed log-HR must be
  beyond this value in `direction`. Typically has the same sign as
  `effect`.

  - Default `null_value` means that significance is the only criterion.

  - E.g. with `direction = "less"`, `log(0.9)` requires an observed HR
    \< 0.9 in addition to significance.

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

- `surv_hr()` returns the PoS as a numeric in 0-1, vectorized over
  numeric arguments (standard R recycling rules apply).

- `surv_hr_n()` returns `events1` (number of events in group 1).

- `surv_hr_sim()` returns a scalar PoS (`output = "pos"`), or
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

- `surv_hr()` computes the Probability of Success (PoS) for
  time-to-event outcomes, using a one-sided Wald z-test on the
  log-hazard ratio.

- `surv_hr_n()` finds the number of events in group 1 for a target PoS.

- `surv_hr_sim()` is a Monte Carlo version in which any parameter may be
  a
  [`distributional`](https://pkg.mitchelloharawild.com/distributional/reference/distributional-package.html)
  or `RBesT::mix*()` object, and `effect` may also be a bayesmeta fit
  (see Simulation inputs).

Covers the **log-rank test**, **Cox PH score/Wald tests**, and
**exponential likelihood ratio test**, all asymptotically equivalent
under proportional hazards. The log-rank test applies only to
superiority (`null_value = 0`); for non-inferiority margins, use the
Wald test. `effect` is the log-hazard ratio `log(HR)`. Both `null_value`
and `crit_value` are on the same log scale, e.g. a non-inferiority
margin of HR = 1.25 is `null_value = log(1.25)`. `surv_hr_sim()`
additionally allows non-normal priors and uncertainty in any parameter.

The closed-form solution can be inspected in `pos:::.surv_hr`. In math
notation for `direction == "less"`: \$\$ \begin{array}{rcll} \mathrm{SE}
&=& \sqrt{1/d_1 + 1/d_2} & \quad \text{Wald SE; } d_1, d_2 =
\text{expected events in group 1, 2} \\\[6pt\] \sigma\_{\mathrm{pred}}
&=& \sqrt{\sigma\_{\mathrm{eff}}^2 + \mathrm{SE}^2} & \quad
\text{predictive SD} \\ (\sigma\_{\mathrm{eff}} = \text{effect\\sd})
\\\[4pt\] c\_\alpha &=& \delta_0 - z\_{1-\alpha}\\\mathrm{SE} & \quad
\text{significance criterion} \\\[4pt\] c &=&
\min\\\bigl(c\_\alpha,\\c\_{\mathrm{value}}\bigr) & \quad \text{success
threshold} \\\[4pt\] \mathrm{PoS} &=& \Phi\\\left(\dfrac{c -
\delta}{\sigma\_{\mathrm{pred}}}\right) & \quad \Phi = \text{standard
normal CDF} \end{array} \$\$ Splitting the total events \\D = d_1 +
d_2\\ by the allocation ratio \\r\\ (group 1:group 2), i.e., \\d_1 =
D\pi\\ and \\d_2 = D(1-\pi)\\ with \\\pi = r/(1+r)\\, gives the
Schoenfeld (1983) SE \\1/\sqrt{D\pi(1-\pi)}\\, which is commonly used,
e.g. by rpact. It assumes that events follow the allocation ratio, which
holds exactly only when HR = 1. Alternatively, split by the expected
events under the assumed `effect` (roughly `events1 = D*r*HR/(r*HR + 1)`
when events are rare). Neither is uniformly more accurate: Schoenfeld is
close at 1:1 allocation, and with unequal allocation the two tend to
bracket the simulated classical power (see the [time-to-event
article](https://novonordisk-opensource.github.io/pos/articles/survival.html)).

## Functions

- `surv_hr_n()`: Minimum number of events in group 1 to achieve a target
  PoS.

- `surv_hr_sim()`: Monte Carlo PoS; inputs may be distributions (see
  Simulation inputs).

## Simulation inputs

Any `surv_hr_sim()` parameter may be a scalar or a distribution:

- A distributional object, e.g.
  `distributional::dist_normal(effect, effect_sd)`.

- An `RBesT::mix*()` object, e.g.
  [`RBesT::mixnorm()`](https://opensource.nibr.com/RBesT/reference/mixnorm.html),
  [`RBesT::mixbeta()`](https://opensource.nibr.com/RBesT/reference/mixbeta.html),
  or a meta-analytic-predictive (MAP) prior from
  [`RBesT::gMAP()`](https://opensource.nibr.com/RBesT/reference/gMAP.html).

- A bayesmeta fit as `effect`. The true effect is then sampled from the
  posterior predictive distribution for a new study. The fit must be on
  the scale of `effect` (e.g. log rate ratio for
  [`negbin_rr_sim()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md)).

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

Schoenfeld DA (1983). "Sample-size formula for the proportional-hazards
regression model." *Biometrics*, **39**(2), 499–503.
[doi:10.2307/2531021](https://doi.org/10.2307/2531021)

## See also

[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)

## Examples

``` r
# PoS for a two-arm trial: 150 events/arm, HR = 0.6
pos::surv_hr(effect = log(0.6), effect_sd = 0.2, events1 = 150, direction = "less")
#> [1] 0.8910176

# With dual criterion: must also observe log-HR < log(0.7)
pos::surv_hr(effect = log(0.6), effect_sd = 0.2,
             events1 = 150, direction = "less", crit_value = log(0.7))
#> [1] 0.747771

# "Greater" direction (test for an increased hazard / harm):
# positive effect with direction = "greater"
pos::surv_hr(effect = log(1.3), effect_sd = 0.2, events1 = 150, direction = "greater")
#> [1] 0.5620184

# Schoenfeld (as in rpact): 300 events, 2:1 randomization -> split events 200/100
pos::surv_hr(effect = log(0.7), effect_sd = 0, events1 = 200, events2 = 100, direction = "less")
#> [1] 0.8295212
if (requireNamespace("rpact", quietly = TRUE)) {
  rpact::getPowerSurvival(
    design = rpact::getDesignGroupSequential(kMax = 1, alpha = 0.025, sided = 1),
    hazardRatio = 0.7, directionUpper = FALSE, allocationRatioPlanned = 2,
    maxNumberOfEvents = 300, maxNumberOfSubjects = 1e5
  )$overallReject
}
#> [1] 0.8295212

# Expected event split under HR = 0.7: q = 2*0.7 / (2*0.7 + 1) = 0.58
pos::surv_hr(effect = log(0.7), effect_sd = 0,
             events1 = 0.58 * 300, events2 = 0.42 * 300, direction = "less")
#> [1] 0.8619534

# One-sample test (historical control): set events2 = Inf
pos::surv_hr(effect = log(0.6), effect_sd = 0.2, events1 = 100, events2 = Inf, direction = "less")
#> [1] 0.9204284

# Plot the predictive distribution with success/failure shading
pos::surv_hr(effect = log(0.6), effect_sd = 0.2, events1 = 150, direction = "less", plot = TRUE)

#> [1] 0.8910176
# Minimum events in group 1 to achieve 80% PoS (events2 = events1 by default)
pos::surv_hr_n(effect = log(0.7), effect_sd = 0.3, pos = 0.8, direction = "less")
#> [1] 760.2846

# Keep the Schoenfeld 2:1 split while searching (total events = 1.5 * events1)
pos::surv_hr_n(effect = log(0.7), effect_sd = 0.2,
               pos = 0.8, events2 = \(e1) e1/2, direction = "less")
#> [1] 386.2485

# One-sample: set events2 = Inf
pos::surv_hr_n(effect = log(0.7), effect_sd = 0.3, pos = 0.8, events2 = Inf, direction = "less")
#> [1] 380.1423
library(distributional)
set.seed(42)

# With distributional priors: matches the closed-form result within Monte Carlo error
pos::surv_hr_sim(effect = dist_normal(log(0.6), 0.3),
                 events1 = 150, direction = "less", crit_value = log(0.75))
#> [1] 0.7566193
pos::surv_hr(effect = log(0.6), effect_sd = 0.3,
             events1 = 150, direction = "less", crit_value = log(0.75))
#> [1] 0.7562113
```
