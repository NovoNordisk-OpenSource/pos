# Probability of Success for a binomial risk-difference test

- `binom_rd()` computes the Probability of Success (PoS) for binary
  outcomes, using a one-sided Wald z-test on the risk difference.

- `binom_rd_n()` finds the sample size in group 1 (`n1`) for a target
  PoS.

- `binom_rd_sim()` is a Monte Carlo version in which any parameter may
  be a
  [`distributional`](https://pkg.mitchelloharawild.com/distributional/reference/distributional-package.html)
  or `RBesT::mix*()` object, and `effect` may also be a bayesmeta fit
  (see Simulation inputs).

## Usage

``` r
binom_rd(
  effect,
  effect_sd,
  prob2,
  n1,
  n2 = n1,
  direction,
  alpha = 0.025,
  null_value = 0,
  crit_value = null_value,
  plot = FALSE,
  invert = FALSE
)

binom_rd_n(
  effect,
  effect_sd,
  prob2,
  pos,
  n2 = NULL,
  direction,
  alpha = 0.025,
  null_value = 0,
  crit_value = null_value,
  interval = c(1, 10^6)
)

binom_rd_sim(
  effect,
  prob2,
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

  Prior mean of the true risk difference, `prob1 - prob2`.

- effect_sd:

  Prior standard deviation of the true risk difference, i.e., the prior
  is `Normal(effect, effect_sd)`.

- prob2:

  Event probability in group 2 (reference).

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

  Null value for the risk difference.

  - Default 0 (prob1 = prob2) tests superiority.

  - Non-inferiority margin: e.g., `null_value = -0.05`.

- crit_value:

  Relevance criterion (dual criterion): the observed risk difference
  must be beyond this value in `direction`. Typically has the same sign
  as `effect`.

  - Default `null_value` means that significance is the only criterion.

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

- `binom_rd()` returns the PoS as a numeric in 0-1, vectorized over
  numeric arguments (standard R recycling rules apply).

- `binom_rd_n()` returns n1 (sample size in group 1).

- `binom_rd_sim()` returns a scalar PoS (`output = "pos"`), or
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

  Dropped draws (see Description) have `power = NaN` and `success = NA`.

## Details

`effect` is the risk difference `prob1 - prob2`. Both `null_value` and
`crit_value` are on the same (identity) scale, e.g. a non-inferiority
margin of 0.05 is `null_value = -0.05`. Requires
`prob1 = prob2 + effect` within (0, 1). `binom_rd_sim()` drops draws
that violate this, with a warning, which is equivalent to truncating the
prior (as with
[`distributional::dist_truncated()`](https://pkg.mitchelloharawild.com/distributional/reference/dist_truncated.html)).
`binom_rd_sim()` additionally allows non-normal priors and uncertainty
in any parameter, and avoids the plug-in bias of evaluating the standard
error (SE) at the point `effect` (relevant when `effect_sd` is large).

The closed-form solution can be inspected in `pos:::.binom_rd`. In math
notation for `direction == "greater"`: \$\$ \begin{array}{rcll}
\mathrm{SE} &=& \sqrt{\dfrac{p_1(1-p_1)}{n_1} + \dfrac{p_2(1-p_2)}{n_2}}
& \quad \text{Wald SE (unpooled), } p_1 = p_2 + \delta \\\[8pt\]
\sigma\_{\mathrm{pred}} &=& \sqrt{\sigma\_{\mathrm{eff}}^2 +
\mathrm{SE}^2} & \quad \text{predictive SD} \\ (\sigma\_{\mathrm{eff}} =
\text{effect\\sd}) \\\[4pt\] c\_\alpha &=& \delta_0 +
z\_{1-\alpha}\\\mathrm{SE} & \quad \text{significance criterion}
\\\[4pt\] c &=& \max\\\bigl(c\_\alpha,\\c\_{\mathrm{value}}\bigr) &
\quad \text{success threshold} \\\[4pt\] \mathrm{PoS} &=&
\Phi\\\left(\dfrac{\delta - c}{\sigma\_{\mathrm{pred}}}\right) & \quad
\Phi = \text{standard normal CDF} \end{array} \$\$

## Functions

- `binom_rd_n()`: Minimum sample size for group 1 to achieve a target
  PoS.

- `binom_rd_sim()`: Monte Carlo PoS; inputs may be distributions (see
  Simulation inputs). A beta prior on `prob2` is natural (e.g.
  `dist_beta(3, 7)` for ~30% events in group 2).

## Simulation inputs

Any `binom_rd_sim()` parameter may be a scalar or a distribution:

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

## See also

[`binom_or()`](https://novonordisk-opensource.github.io/pos/reference/binom_or.md),
[`binom_rr()`](https://novonordisk-opensource.github.io/pos/reference/binom_rr.md),
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)

## Examples

``` r
# PoS for a two-arm trial: 400 participants/arm, expected risk difference 0.1
# (30% events in group 2)
pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 400, direction = "greater")
#> [1] 0.7767764

# Dual criterion: trial is successful only if also observed RD > 0.05
pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3,
              n1 = 400, direction = "greater", crit_value = 0.05)
#> [1] 0.7767764

# Validate against classical power when effect_sd = 0:
pos::binom_rd(effect = 0.1, effect_sd = 0, prob2 = 0.3,
              n1 = 300, direction = "greater", alpha = 0.05)
#> [1] 0.8256555
if (requireNamespace("pwrss", quietly = TRUE)) {
  pwrss::power.z.twoprops(prob1 = 0.4, prob2 = 0.3, n2 = 300, alpha = 0.05,
    alternative = "one.sided", std.error = "unpooled", verbose = FALSE)$power
}
#> [1] 0.8256555

# One-sample test: set n2 = Inf
pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3,
              n1 = 400, n2 = Inf, direction = "greater")
#> [1] 0.9102666

# "Less" direction (group 1 risk < group 2 risk): negative effect with direction = "less"
pos::binom_rd(effect = -0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 400, direction = "less")
#> [1] 0.8277877

# Plot the predictive distribution with success/failure shading
pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3,
              n1 = 400, direction = "greater", plot = TRUE)

#> [1] 0.7767764

# One-sample: PoS of observing an event rate below 8%,
# given 100 events in 2000 historical participants
pos::binom_rd(
  effect = 100 / 2000,  # historical event rate
  effect_sd = sqrt((100 / 2000) * (1 - (100 / 2000)) / 2000),  # historical SE as prior SD
  prob2 = 0,    # 0 makes `effect` the event probability rather than a risk difference
  n1 = 50,      # small sample size to illustrate the Wald approximation
  n2 = Inf,     # one-sample design: group 2 is a known value
  alpha = 1,    # no significance requirement: crit_value is the only criterion
  direction = "less",
  crit_value = 0.08,  # success is an observed rate below 8%
  plot = TRUE   # notice predictive mass below 0 (Wald approximation)
)

#> [1] 0.8318208
# Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
pos::binom_rd_n(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, pos = 0.8, direction = "greater")
#> [1] 435.5875

# One-sample: set n2 = Inf
pos::binom_rd_n(effect = 0.1, effect_sd = 0.03, prob2 = 0.3,
                pos = 0.8, n2 = Inf, direction = "greater")
#> [1] 232.3133
library(distributional)
set.seed(42)

# Scalar inputs: equivalent to pos::binom_rd(effect_sd = 0)
pos::binom_rd_sim(effect = 0.1, prob2 = 0.3, n1 = 300, direction = "greater")
#> [1] 0.7330373

# With distributional priors: should be close to the closed-form result
pos::binom_rd_sim(effect = dist_normal(0.1, 0.03), prob2 = 0.3,
                  n1 = 300, direction = "greater", ndraws = 1e5)
#> [1] 0.689092
pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 300, direction = "greater")
#> [1] 0.6885533

# Beta prior on prob2
pos::binom_rd_sim(effect = 0.1, prob2 = dist_beta(3, 7),
                  n1 = 300, direction = "greater", ndraws = 1e5)
#> [1] 0.7715601
```
