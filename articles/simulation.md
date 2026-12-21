# Simulation and priors

Each closed-form Probability of Success (PoS) function has a `*_sim()`
variant,
e.g. [`pos::normal_diff_sim()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md).
Instead of `effect_sd`, any parameter can have a prior. It works like
this:

1.  Draw `ndraws` values of every parameter from its prior.
2.  Compute power for each draw, i.e., with `effect_sd = 0`.
3.  Average across draws. This is the PoS.

Use `*_sim()` when

- nuisance parameters are uncertain, e.g. `resid_sd`, `prob2`, `mean2`,
  `dispersion`, or the sample size itself.
- the prior on the effect is not normal, e.g. a robust mixture or a
  meta-analysis.
- you want to explore the draws.

## Same result as closed-form

With a normal prior on the effect and fixed nuisance parameters, the
simulation reproduces the closed-form solution up to Monte Carlo error:

``` r

library(distributional)
pos::normal_diff_sim(effect = dist_normal(2, 1), resid_sd = 3, n1 = 100, direction = "greater")
#> [1] 0.8571598
pos::normal_diff(effect = 2, effect_sd = 1, resid_sd = 3, n1 = 100, direction = "greater")
#> [1] 0.8589587
```

For binomial, negative binomial, and Poisson effect measures, the
standard error depends on the effect. The closed-form evaluates it at
the point `effect` (a “plug-in” approximation), whereas `*_sim()`
evaluates it for each draw. The difference is usually negligible, but
can reach a few percentage points when `effect_sd` is large and events
are rare:

``` r

pos::binom_or_sim(effect = dist_normal(log(2), 0.8), prob2 = 0.05, n1 = 200, direction = "greater")
#> [1] 0.4642918
pos::binom_or(effect = log(2), effect_sd = 0.8, prob2 = 0.05, n1 = 200, direction = "greater")
#> [1] 0.4560864
```

## Uncertainty on everything

Any parameter can take a
[`distributional`](https://pkg.mitchelloharawild.com/distributional/)
object, including the sample size and success criteria. Below, the
residual SD is uncertain, recruitment may fall short, and the
non-inferiority margin is not yet settled, somewhere between 0.2 and
0.3:

``` r

pos::normal_diff_sim(
  effect = dist_normal(0, 0.1),
  resid_sd = dist_lognormal(log(1), 0.15),
  n1 = dist_uniform(250, 300),
  direction = "greater",
  null_value = dist_uniform(-0.3, -0.2)
)
#> [1] 0.7259566
```

Non-normal priors work too. For example, if earlier data rule out harm,
truncate the effect prior at zero:

``` r

pos::normal_diff_sim(effect = dist_truncated(dist_normal(0.2, 0.2), lower = 0), resid_sd = 1, n1 = 150, direction = "greater")
#> [1] 0.5420102
```

If you added `plot = TRUE` you would see a relatively smooth plot with
density below the effect-truncation at `lower = 0`. That is because the
plot shows the prior predictive - not the prior itself. Increasing
`n1 = Inf` more cleanly visualize the prior, albeit with some kernel
smoothing for plotting.

## `RBesT` mixtures

[`RBesT`](https://opensource.nibr.com/RBesT/) `mix*()` objects are
accepted for any parameter. This makes it easy to use
meta-analytic-predictive (MAP) priors from
[`RBesT::gMAP()`](https://opensource.nibr.com/RBesT/reference/gMAP.html),
or to make an informative prior robust by mixing in a vague component:

``` r

effect_prior = RBesT::mixnorm(
  inf = c(0.8, 0.3, 0.1),  # Weight, mean, SD
  rob = c(0.2, 0, 1),      # Vague component
  sigma = 1
)
pos::normal_diff_sim(effect = effect_prior, resid_sd = 1, n1 = 200, direction = "greater")
#> [1] 0.698313
```

## Meta-analysis with `bayesmeta`

A [`bayesmeta`](https://cran.r-project.org/package=bayesmeta) fit can be
passed as `effect`. The true effect in the new study is then drawn from
the posterior predictive distribution, including uncertainty in both the
overall effect and the between-study heterogeneity. Here, three earlier
studies of a log rate ratio:

``` r

fit = bayesmeta::bayesmeta(
  y = log(c(0.70, 0.76, 0.66)),
  sigma = c(0.16, 0.19, 0.21),
  tau.prior = function(tau) bayesmeta::dhalfnormal(tau, scale = 0.25)
)
pos::negbin_rr_sim(effect = fit, mean2 = 1.2, dispersion = 0.5, n1 = 150, direction = "less")
#> [1] 0.6211993
```

The fit must be on the scale of `effect` (log rate ratio here).

## Working with draws

`output = "draws"` returns one row per draw:

``` r

draws = pos::normal_diff_sim(
  effect = dist_normal(0.3, 0.2),
  resid_sd = dist_lognormal(log(1), 0.2),
  n1 = 200,
  direction = "greater",
  output = "draws"
)
head(draws)
#>        effect  resid_sd  n1  n2 alpha null_value         se crit_alpha
#> 1 0.115335864 0.7705730 200 200 0.025          0 0.07705730  0.1510295
#> 2 0.007013131 0.8461177 200 200 0.025          0 0.08461177  0.1658360
#> 3 0.196117502 1.0951275 200 200 0.025          0 0.10951275  0.2146410
#> 4 0.412771608 0.7845653 200 200 0.025          0 0.07845653  0.1537720
#> 5 0.329255044 0.9109483 200 200 0.025          0 0.09109483  0.1785426
#> 6 0.784638735 1.5309601 200 200 0.025          0 0.15309601  0.3000627
#>   crit_value threshold     power   estimate success
#> 1          0 0.1510295 0.3216072 0.05704170   FALSE
#> 2          0 0.1658360 0.0302537 0.08383806   FALSE
#> 3          0 0.2146410 0.4328413 0.17121789   FALSE
#> 4          0 0.1537720 0.9995186 0.46187965    TRUE
#> 5          0 0.1785426 0.9509826 0.35650989    TRUE
#> 6          0 0.3000627 0.9992251 0.82633988    TRUE
```

The columns follow the computation:

- The drawn parameters, in argument order.
- `se`: the standard error (SE) of the estimate given the drawn values.
- `crit_alpha` (significance criterion), `crit_value` (relevance
  criterion), and `threshold` (success criterion - the strictest of the
  two).
- `power`: power given the drawn values, i.e., the probability that the
  estimate meets all criteria.
- `estimate`: one simulated observed effect estimate,
  `effect + se * rnorm(1)`.
- `success`: whether `estimate` is on the success side of `threshold`,
  as in
  [`joint_sim()`](https://novonordisk-opensource.github.io/pos/reference/joint.md).

For example, `mean(draws$threshold == draws$crit_value)` is the share of
draws in which the relevance criterion is the stricter one.

The mean of `power` is the PoS, and its Monte Carlo error is small. The
mean of `success` is also the PoS, but with more Monte Carlo error:

``` r

mean(draws$power)
#> [1] 0.6692352
sd(draws$power) / sqrt(nrow(draws))  # Monte Carlo SE
#> [1] 0.001133011
mean(draws$success)
#> [1] 0.66841
sd(draws$success) / sqrt(nrow(draws))  # Larger Monte Carlo SE
#> [1] 0.001488759
```

The draws let you work backwards. For example, how much of the PoS comes
from scenarios where the treatment truly works? Or how much comes from
scenarios where the true effect is negligible?

``` r

mean(draws$power * (draws$effect > 0.1))   # P(success and true effect > 0.1)
#> [1] 0.6603743
mean(draws$power * (draws$effect <= 0.1))  # P(success and true effect <= 0.1)
#> [1] 0.008860872
```

Or which parameter matters most:

``` r

par(mfrow = c(1, 2))
plot(power ~ effect, data = draws[1:2000, ], pch = 16, cex = 0.4)
plot(power ~ resid_sd, data = draws[1:2000, ], pch = 16, cex = 0.4)
```

![](simulation_files/figure-html/unnamed-chunk-11-1.png)

The true effect drives PoS much more than the residual SD does. See
[Plotting](https://novonordisk-opensource.github.io/pos/articles/plotting.md)
for `ggplot2` versions.

## True and false positives

PoS typically focuses just on the **outcome** meeting success criteria.
This ignores the **true value** and thus also ignores the possibility of
false positives. Because positive effects are usually expected and
`alpha` is usually strict, the probability of a false positive is
usually low. But when a zero effect is plausible and the relevance
criterion dominates, it is worth assessing.

Say 25% of the candidate treatments in this field have effects around
zero and the other 75% work with an effect around 0.2. Then the effect
prior is a mixture:

``` r

draws = pos::normal_diff_sim(
  effect = dist_mixture(dist_normal(0.0, 0.1), dist_normal(0.2, 0.1), weights = c(0.25, 0.75)),
  resid_sd = 1,
  n1 = 200,
  direction = "greater",
  alpha = 1,  # No statistical significance criterion; only crit_value = 0
  output = "draws"
)
```

Plot the simulated estimate against the true effect. Estimates above the
threshold (horizontal line) are successes. They are true positives if
the true effect is positive (green) and false positives otherwise (red).
Estimates below the threshold are not successes (black):

``` r

# Categorize outcomes
plot_draws = draws[1:4000, ]
outcome = ifelse(!plot_draws$success, "black", ifelse(plot_draws$effect > 0, "forestgreen", "red"))

# Plot
plot(estimate ~ effect, data = plot_draws, col = outcome, pch = 16, cex = 0.5,
     xlab = "True effect", ylab = "Estimated effect")

# Annotate plot
abline(h = plot_draws$threshold[1], v = 0, lty = 2)
legend("bottomright", c("True positive", "False positive", "No success"),
       col =          c("forestgreen",   "red",            "black"),
       pch = 16, bty = "n")
```

![](simulation_files/figure-html/unnamed-chunk-13-1.png)

The probability of each outcome:

``` r

c(
  true_pos = mean(draws$power * (draws$effect > 0)),
  false_pos = mean(draws$power * (draws$effect <= 0)),
  no_success = mean(1 - draws$power)
)
#>   true_pos  false_pos no_success 
#> 0.77828557 0.03778517 0.18392926
```

They sum to 1, and the PoS is `true_pos + false_pos`.
