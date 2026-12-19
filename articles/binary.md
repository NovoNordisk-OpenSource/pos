# Binary outcomes

Binary outcomes (responder/non-responder, cured/not cured, converted/not
converted) can be compared on three scales, each with its own function:

| Function | `effect` | Typical analysis |
|----|----|----|
| [`pos::binom_or()`](https://novonordisk-opensource.github.io/pos/reference/binom_or.md) | log odds ratio | Logistic regression |
| [`pos::binom_rr()`](https://novonordisk-opensource.github.io/pos/reference/binom_rr.md) | log risk ratio | Log-binomial or modified Poisson regression |
| [`pos::binom_rd()`](https://novonordisk-opensource.github.io/pos/reference/binom_rd.md) | risk difference, `prob1 - prob2` | Unpooled two-proportion z-test |

All take the event probability in group 2, `prob2`. The examples below
use `direction = "greater"` (more events is better), with group 1 as the
treatment group and group 2 as the control group.

## Same truth, three tests

Say that 30% respond on control and 45% on treatment. The three effect
measures answer the same question, but with slightly different power:

``` r

prob1 = 0.45
prob2 = 0.30
odds = function(p) p / (1 - p)

c(
  or = pos::binom_or(effect = log(odds(prob1) / odds(prob2)), effect_sd = 0, prob2 = prob2, n1 = 150, direction = "greater"),
  rr = pos::binom_rr(effect = log(prob1 / prob2), effect_sd = 0, prob2 = prob2, n1 = 150, direction = "greater"),
  rd = pos::binom_rd(effect = prob1 - prob2, effect_sd = 0, prob2 = prob2, n1 = 150, direction = "greater")
)
#>        or        rr        rd 
#> 0.7609494 0.7497201 0.7752079
```

Choose the effect measure that matches the planned analysis. `effect_sd`
must be on the same scale as `effect`. All three use Wald z-tests, which
can be several percentage points off exact tests below about 50 per
group. See [Small
samples](https://novonordisk-opensource.github.io/pos/articles/validation.html#small-samples).

## Probability of Success (PoS)

Typically, the effect estimate comes from an earlier study, e.g. the
treatment coefficient and its standard error (SE) from a logistic
regression. Say it found a log odds ratio of `log(1.9)` with an SE of
0.25:

``` r

pos::binom_or(effect = log(1.9), effect_sd = 0.25, prob2 = 0.3, n1 = 150, direction = "greater", plot = TRUE)
#> [1] 0.6842937
```

![](binary_files/figure-html/unnamed-chunk-3-1.png)

Notice that the x-axis is on the odds ratio scale, though the
computations are on the Wald scale (log odds ratio).

## Uncertain group 2 probability

The event probability in group 2 is rarely known exactly. A beta prior
is natural. Here, 30 out of 100 historical controls responded, i.e.,
`Beta(30, 70)`:

``` r

library(distributional)
pos::binom_or_sim(
  effect = dist_normal(log(1.9), 0.25),
  prob2 = dist_beta(30, 70),
  n1 = 150,
  direction = "greater"
)
#> [1] 0.6776094
```

The `*_sim()` functions also evaluate the standard error at each drawn
effect instead of only at the point `effect` (the “plug-in”
approximation), so it is slightly more accurate than the closed-form
when `effect_sd` is large. See [Simulation and
priors](https://novonordisk-opensource.github.io/pos/articles/simulation.md).

## Low event probabilities: A/B test

Risk ratios are natural when events are rare. Say that 4% of website
visitors currently sign up and that a redesign is expected to increase
this by 10-30% (a relative increase). How many visitors are needed per
arm for 80% PoS?

``` r

pos::binom_rr_n(
  effect = log(1.2), effect_sd = 0.05,  # RR 1.2, roughly 1.1 to 1.3
  prob2 = 0.04,
  pos = 0.8,
  direction = "greater"
)
#> [1] 12334.63
```

[`binom_rr()`](https://novonordisk-opensource.github.io/pos/reference/binom_rr.md)
requires `prob1 = prob2 * exp(effect) < 1`. With a higher `prob2`, the
odds ratio or risk difference are safer choices.

## Non-inferiority on the risk difference

For a cure rate of 85% where the new treatment must not be more than 10
percentage points worse, set `null_value = -0.10`:

``` r

pos::binom_rd(effect = 0, effect_sd = 0.03, prob2 = 0.85, n1 = 200, direction = "greater", null_value = -0.10, plot = TRUE)
#> [1] 0.7400811
```

![](binary_files/figure-html/unnamed-chunk-6-1.png)

See [Defining
success](https://novonordisk-opensource.github.io/pos/articles/success.md)
for more about `null_value` and `crit_value`.

## One-sample tests

Set `n2 = Inf` to compare against a known rate, e.g. a historical
response rate or a performance benchmark. An infinite group 2 has no
sampling error, so `prob2` acts as a known point value and `effect` is
group 1’s difference from it (here on the log-odds scale):

``` r

pos::binom_or(effect = log(1.9), effect_sd = 0.25, prob2 = 0.3, n1 = 80, n2 = Inf, direction = "greater")
#> [1] 0.7253099
```

## Sample size

All three effect measures have an `_n()` function. Here for the same
scenario as above (30% vs. 45% responders), with `effect_sd` translated
between scales:

``` r

# log(odds ratio)
pos::binom_or_n(effect = log(1.9), effect_sd = 0.25, prob2 = 0.3, pos = 0.8, direction = "greater")
#> [1] 238.5851

# log(risk ratio)
pos::binom_rr_n(effect = log(1.5), effect_sd = 0.14, prob2 = 0.3, pos = 0.8, direction = "greater")
#> [1] 223.9725

# Risk difference
pos::binom_rd_n(effect = 0.15, effect_sd = 0.06, prob2 = 0.3, pos = 0.8, direction = "greater")
#> [1] 231.4049
```

Derivations of the standard errors are in
[Mathematics](https://novonordisk-opensource.github.io/pos/articles/mathematics.html#binomial_odds_ratio).
