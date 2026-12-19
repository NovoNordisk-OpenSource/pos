# Validation against other packages

With `effect_sd = 0`, the Probability of Success (PoS) is classical
power, so {pos} can be checked against established power software. With
`effect_sd > 0`, the normal family can be checked against the PoS
functions in `RBesT`. These checks are part of the {pos} test suite.
Here they are side by side (one-sided tests at `alpha = 0.05` unless
stated otherwise):

Show code

``` r

# Helpers for RBesT and rpact
flat = RBesT::mixnorm(c(1, 0, 1e6), sigma = 2 * sqrt(2))  # Approximately flat analysis prior
design = rpact::getDesignGroupSequential(kMax = 1, alpha = 0.025, sided = 1)

checks = tibble::tribble(
  ~test, ~compared_to, ~pos, ~other,

  "Mean difference (z-test)", "pwr::pwr.t.test()",
  pos::normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 0.9, n1 = 100, direction = "greater", alpha = 0.05),
  pwr::pwr.t.test(d = 0.3 / 0.9, n = 100, alternative = "greater")$power,

  "Mean difference, one-sample (z-test)", "stats::power.t.test()",
  pos::normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 0.9, n1 = 60, n2 = Inf, direction = "greater", alpha = 0.05),
  power.t.test(delta = 0.3, sd = 0.9, n = 60, type = "one.sample", alternative = "one.sided")$power,

  "Mean difference, PoS", "RBesT::pos1S()",
  pos::normal_diff(effect = 0.8, effect_sd = 0.3, resid_sd = 2, n1 = 100, direction = "greater", alpha = 0.025),
  RBesT::pos1S(flat, n = 100, decision = RBesT::decision1S(0.975, 0, lower.tail = FALSE), sigma = 2 * sqrt(2))(
    RBesT::mixnorm(c(1, 0.8, 0.3), sigma = 2 * sqrt(2))),

  "Mean difference, PoS, dual criterion", "RBesT::pos2S()",
  pos::normal_diff(effect = 0.5, effect_sd = 0.2, resid_sd = 1, n1 = 60, n2 = 40, direction = "greater", alpha = 0.025, crit_value = 0.3),
  RBesT::pos2S(RBesT::mixnorm(c(1, 0, 1e3), sigma = 1), RBesT::mixnorm(c(1, 0, 1e3), sigma = 1), 60, 40,
               RBesT::decision2S(c(0.975, 0.5), c(0, 0.3), lower.tail = FALSE), sigma1 = 1, sigma2 = 1)(
    RBesT::mixnorm(c(1, 0.5, 0.2), sigma = 1), RBesT::mixnorm(c(1, 0, 1e-6), sigma = 1)),

  "Log odds ratio", "pwrss::power.z.logistic()",
  pos::binom_or(effect = log(1.5), effect_sd = 0, prob2 = 0.3, n1 = 300, direction = "greater", alpha = 0.05),
  pwrss::power.z.logistic(base.prob = 0.3, odds.ratio = 1.5, n = 600, alpha = 0.05,
                          alternative = "one.sided", distribution = "bernoulli", verbose = 0)$power,

  "Risk difference (unpooled)", "pwrss::power.z.twoprops()",
  pos::binom_rd(effect = 0.1, effect_sd = 0, prob2 = 0.3, n1 = 300, direction = "greater", alpha = 0.05),
  pwrss::power.z.twoprops(prob1 = 0.4, prob2 = 0.3, n2 = 300, alpha = 0.05,
                          alternative = "one.sided", std.error = "unpooled", verbose = FALSE)$power,

  "Negative binomial log rate ratio", "PASSED::power_NegativeBinomial()",
  pos::negbin_rr(effect = log(1.9 / 2.5), effect_sd = 0, mean2 = 2.5, dispersion = 1 / 3, n1 = 100, direction = "less", alpha = 0.05),
  PASSED::power_NegativeBinomial(mu1 = 1.9, mu2 = 2.5, theta = 3, n1 = 100, n2 = 100,
                                 alternative = "one.sided", approach = 2)$power,

  "Poisson log rate ratio", "PASSED::power_Poisson()",
  pos::poisson_rr(effect = log(1.9 / 2.5), effect_sd = 0, mean2 = 2.5, n1 = 100, direction = "less", alpha = 0.05),
  PASSED::power_Poisson(lambda1 = 1.9, lambda2 = 2.5, n1 = 100, n2 = 100, alternative = "one.sided")$power,

  "Log hazard ratio (Schoenfeld), 2:1", "rpact::getPowerSurvival()",
  pos::surv_hr(effect = log(0.75), effect_sd = 0, events1 = 160, events2 = 80, direction = "less", alpha = 0.025),
  rpact::getPowerSurvival(design, hazardRatio = 0.75, directionUpper = FALSE, allocationRatioPlanned = 2,
                          maxNumberOfEvents = 240, maxNumberOfSubjects = 1e5)$overallReject
)

checks$difference = checks$pos - checks$other
knitr::kable(checks, digits = 4, col.names = c("Test", "Compared to", "pos", "Other", "Difference"))
```

| Test | Compared to | pos | Other | Difference |
|:---|:---|---:|---:|---:|
| Mean difference (z-test) | pwr::pwr.t.test() | 0.7618 | 0.7593 | 0.0025 |
| Mean difference, one-sample (z-test) | stats::power.t.test() | 0.8257 | 0.8179 | 0.0078 |
| Mean difference, PoS | RBesT::pos1S() | 0.7243 | 0.7243 | 0.0001 |
| Mean difference, PoS, dual criterion | RBesT::pos2S() | 0.6367 | 0.6367 | 0.0000 |
| Log odds ratio | pwrss::power.z.logistic() | 0.7584 | 0.7597 | -0.0012 |
| Risk difference (unpooled) | pwrss::power.z.twoprops() | 0.8257 | 0.8257 | 0.0000 |
| Negative binomial log rate ratio | PASSED::power_NegativeBinomial() | 0.7018 | 0.7018 | 0.0000 |
| Poisson log rate ratio | PASSED::power_Poisson() | 0.8862 | 0.8725 | 0.0137 |
| Log hazard ratio (Schoenfeld), 2:1 | rpact::getPowerSurvival() | 0.5561 | 0.5561 | 0.0000 |

The differences are due to:

- **t vs. z**: {pos} uses the normal distribution throughout, so it is
  slightly above `pwr` and
  [`power.t.test()`](https://rdrr.io/r/stats/power.t.test.html), which
  use the t distribution. The difference vanishes with larger samples
  (see [Small samples](#small-samples)).
- **Logistic regression**: `pwrss` applies a variance correction
  (Demidenko) on top of the Wald test.
- **Poisson**:
  [`PASSED::power_Poisson()`](https://rdrr.io/pkg/PASSED/man/power_Poisson.html)
  uses a square-root (variance-stabilizing) transformation of the rates
  instead of the Wald test on the log rate ratio.
- **`RBesT`**: the “flat” analysis prior is a very wide normal, not
  truly flat.

## Small samples

The closed-form functions use Wald z-tests, which are large-sample
approximations, whereas small trials are often analyzed with exact
tests. Here, classical power from {pos} (`effect_sd = 0`) is compared
with the exact power of such tests, at one-sided `alpha = 0.025`. The
difference is a rough guide to the error in PoS.

Show code

``` r

# Exact power for t-test
t_power = function(n) pwr::pwr.t.test(d = 0.9, n = n, sig.level = 0.025, alternative = "greater")$power

# Exact power of the one-sided Fisher test (more events in group 1), by enumerating all outcomes
fisher_power = function(prob1, prob2, n, alpha = 0.025) {
  x = expand.grid(x1 = 0:n, x2 = 0:n)
  p_value = phyper(x$x1 - 1, n, n, x$x1 + x$x2, lower.tail = FALSE)
  sum(dbinom(x$x1, n, prob1) * dbinom(x$x2, n, prob2) * (p_value <= alpha))
}

# Exact power of the conditional Poisson test (fewer events in group 1): given the total count, group 1's count is binomial
poisson_power = function(mean1, mean2, n, alpha = 0.025) {
  x = expand.grid(x1 = 0:qpois(1 - 1e-9, n * mean1), x2 = 0:qpois(1 - 1e-9, n * mean2))
  p_value = pbinom(x$x1, x$x1 + x$x2, 0.5)
  sum(dpois(x$x1, n * mean1) * dpois(x$x2, n * mean2) * (p_value <= alpha))
}

# Exact power of the F-test for exponential event times with d events per group (lower hazard in group 1):
# total follow-up time is Gamma(d, hazard) per group, so the ratio of mean times is F(2d, 2d) / HR
f_power = function(hr, d, alpha = 0.025) {
  pf(hr * qf(1 - alpha, 2 * d, 2 * d), 2 * d, 2 * d, lower.tail = FALSE)
}

# Do comparison
small = tibble::tribble(
  ~test, ~n, ~compared_to, ~pos, ~exact,
  "Mean difference",       10, "t-test",                pos::normal_diff(effect = 0.9, effect_sd = 0, resid_sd = 1, n1 = 10, direction = "greater"), t_power(10),
  "Mean difference",       20, "t-test",                pos::normal_diff(effect = 0.9, effect_sd = 0, resid_sd = 1, n1 = 20, direction = "greater"), t_power(20),
  "Risk difference",       20, "Fisher's exact test",   pos::binom_rd(effect = 0.3, effect_sd = 0, prob2 = 0.2, n1 = 20, direction = "greater"), fisher_power(0.5, 0.2, 20),
  "Risk difference",       40, "Fisher's exact test",   pos::binom_rd(effect = 0.3, effect_sd = 0, prob2 = 0.2, n1 = 40, direction = "greater"), fisher_power(0.5, 0.2, 40),
  "Log risk ratio",        20, "Fisher's exact test",   pos::binom_rr(effect = log(2.5), effect_sd = 0, prob2 = 0.2, n1 = 20, direction = "greater"), fisher_power(0.5, 0.2, 20),
  "Log risk ratio",        40, "Fisher's exact test",   pos::binom_rr(effect = log(2.5), effect_sd = 0, prob2 = 0.2, n1 = 40, direction = "greater"), fisher_power(0.5, 0.2, 40),
  "Log odds ratio",        20, "Fisher's exact test",   pos::binom_or(effect = log(4), effect_sd = 0, prob2 = 0.2, n1 = 20, direction = "greater"), fisher_power(0.5, 0.2, 20),
  "Log odds ratio",        40, "Fisher's exact test",   pos::binom_or(effect = log(4), effect_sd = 0, prob2 = 0.2, n1 = 40, direction = "greater"), fisher_power(0.5, 0.2, 40),
  "Poisson log rate ratio", 10, "Exact conditional test", pos::poisson_rr(effect = log(0.5), effect_sd = 0, mean2 = 2, n1 = 10, direction = "less"), poisson_power(1, 2, 10),
  "Poisson log rate ratio", 20, "Exact conditional test", pos::poisson_rr(effect = log(0.5), effect_sd = 0, mean2 = 2, n1 = 20, direction = "less"), poisson_power(1, 2, 20),
  "Log hazard ratio",      10, "Exact F-test (exponential)", pos::surv_hr(effect = log(0.5), effect_sd = 0, events1 = 10, direction = "less"), f_power(0.5, 10),
  "Log hazard ratio",      20, "Exact F-test (exponential)", pos::surv_hr(effect = log(0.5), effect_sd = 0, events1 = 20, direction = "less"), f_power(0.5, 20)
)

small$difference = small$pos - small$exact
knitr::kable(small, digits = 3, col.names = c("Test", "n per group", "Compared to", "pos", "Exact", "Difference"))
```

| Test | n per group | Compared to | pos | Exact | Difference |
|:---|---:|:---|---:|---:|---:|
| Mean difference | 10 | t-test | 0.521 | 0.478 | 0.043 |
| Mean difference | 20 | t-test | 0.812 | 0.792 | 0.020 |
| Risk difference | 20 | Fisher’s exact test | 0.554 | 0.409 | 0.144 |
| Risk difference | 40 | Fisher’s exact test | 0.842 | 0.749 | 0.093 |
| Log risk ratio | 20 | Fisher’s exact test | 0.449 | 0.409 | 0.040 |
| Log risk ratio | 40 | Fisher’s exact test | 0.736 | 0.749 | -0.013 |
| Log odds ratio | 20 | Fisher’s exact test | 0.491 | 0.409 | 0.081 |
| Log odds ratio | 40 | Fisher’s exact test | 0.782 | 0.749 | 0.032 |
| Poisson log rate ratio | 10 | Exact conditional test | 0.432 | 0.373 | 0.059 |
| Poisson log rate ratio | 20 | Exact conditional test | 0.716 | 0.702 | 0.014 |
| Log hazard ratio | 10 | Exact F-test (exponential) | 0.341 | 0.322 | 0.018 |
| Log hazard ratio | 20 | Exact F-test (exponential) | 0.592 | 0.580 | 0.011 |

The differences are due to:

- **Mean difference**: the z-test ignores that `resid_sd` is estimated,
  so it is optimistic. The difference is about 2 percentage points at 20
  per group.
- **Binary outcomes**: the error depends on the effect measure. The risk
  difference is the most optimistic, the odds ratio is within about 3
  percentage points from 40 per group, and the risk ratio is the
  closest.
- **Poisson**: what matters is the number of events, not participants.
  At 20 per group (about 60 expected events), the difference is below 2
  percentage points.
- **Hazard ratio**: here `n` is events per group, as in
  [`surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md).
  The exact F-test assumes exponential event times and a fixed number of
  events per group. The difference is below 2 percentage points from 10
  events per group.

## Simulation vs. closed-form

For each family, the `_sim()` variant with a normal prior reproduces the
closed-form solution up to Monte Carlo error when the standard error
does not depend on the effect
([`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md),
[`surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)),
and up to the small plug-in approximation otherwise. See [Simulation and
priors](https://novonordisk-opensource.github.io/pos/articles/simulation.md).

``` r

library(distributional)
pos::surv_hr_sim(effect = dist_normal(log(0.7), 0.2), events1 = 150, direction = "less", ndraws = 1e6)
#> [1] 0.7133239
pos::surv_hr(effect = log(0.7), effect_sd = 0.2, events1 = 150, direction = "less")
#> [1] 0.7137814
```
