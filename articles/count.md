# Count outcomes

Count outcomes are the number of events per participant,
e.g. exacerbations, falls, hospital admissions, or defects per unit.
{pos} has four functions to compute their Probability of Success (PoS):

| Function | `effect` | Typical analysis |
|----|----|----|
| [`pos::negbin_rr()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md) | log rate ratio, `log(mean1/mean2)` | Negative binomial regression |
| [`pos::negbin_rd()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rd.md) | rate difference, `mean1 - mean2` | Wald test on the rate difference |
| [`pos::poisson_rr()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rr.md) | log rate ratio | Poisson regression |
| [`pos::poisson_rd()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rd.md) | rate difference | Wald test on the rate difference |

The examples use `direction = "less"`, since fewer events is typically
better in clinical trials. So a beneficial `effect` is negative.

## Rate ratio

Say that group 2 (control) has 1.6 events per year, the trial runs for
one year, and the expected rate ratio is 0.7 (a 30% reduction) with a
standard error (SE) of 0.15 on the log scale. Here, `mean2` is the
expected number of events per participant over the follow-up, i.e., rate
times duration. `dispersion` is the overdispersion parameter \phi in
\mathrm{Var}(Y) = \mu + \phi\mu^2:

``` r

pos::negbin_rr(
  effect = log(0.7), effect_sd = 0.15,  # Normal(log(0.7), 0.15)
  mean2 = 1.6 * 1,   # Group 2 rate x follow-up time
  dispersion = 0.8,  # Overdispersion phi = 1/theta
  n1 = 150,          # 150 in each of two groups (n2=n1 by default)
  direction = "less",
  plot = TRUE
)
#> [1] 0.6391435
```

![](count_files/figure-html/unnamed-chunk-2-1.png)

A negative binomial regression of earlier data gives all the inputs:
`effect` and `effect_sd` are the treatment coefficient and its SE,
`mean2` is the fitted mean in group 2, and `dispersion` is \phi =
1/\theta, where \theta is what
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) reports as
`theta` and [`rnbinom()`](https://rdrr.io/r/stats/NegBinomial.html)
takes as `size`. SAS `PROC GENMOD` reports \phi directly.

## Follow-up time

Longer follow-up increases `mean2` and hence the information per
participant. But with overdispersion, the returns diminish quickly:

``` r

years = c(0.5, 1, 2, 3, 4)
pos::negbin_rr(effect = log(0.7), effect_sd = 0.15, mean2 = 1.6 * years, dispersion = 0.8, n1 = 150, direction = "less")
#> [1] 0.5209102 0.6391435 0.7146955 0.7424759 0.7568253
```

## Don’t ignore overdispersion

[`pos::poisson_rr()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rr.md)
is
[`negbin_rr()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md)
with `dispersion = 0`. Using it when the data are overdispersed
overestimates PoS:

``` r

pos::poisson_rr(effect = log(0.7), effect_sd = 0.15, mean2 = 1.6, n1 = 150, direction = "less")
#> [1] 0.8114402
pos::negbin_rr(effect = log(0.7), effect_sd = 0.15, mean2 = 1.6, dispersion = 0.8, n1 = 150, direction = "less")
#> [1] 0.6391435
```

## Requiring a relevant effect

Use `crit_value` to also require that the observed rate reduction
exceeds, say, 30%:

``` r

pos::negbin_rr(effect = log(0.7), effect_sd = 0.15, mean2 = 1.6, dispersion = 0.8, n1 = 150, direction = "less", crit_value = log(0.7), plot = TRUE)
#> [1] 0.5
```

![](count_files/figure-html/unnamed-chunk-5-1.png)

The plot shows that `crit_value` is now the dominating success
criterion. A less strict `crit_value` may not change anything, because
significance already requires a large observed effect in this design.

For a non-inferiority test with a rate ratio margin of 1.25, use
`null_value = log(1.25)`. See [Defining
success](https://novonordisk-opensource.github.io/pos/articles/success.md).

## Uncertain group 2 rate and overdispersion

Both `mean2` and `dispersion` are often poorly known from historical
data.
[`pos::negbin_rr_sim()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md)
accepts a prior on any parameter:

``` r

library(distributional)
pos::negbin_rr_sim(
  effect = dist_normal(log(0.7), 0.15),        # Same prior as above
  mean2 = dist_lognormal(log(1.6), 0.2),       # Group 2 rate centered on 1.6
  dispersion = dist_lognormal(log(0.8), 0.4),  # Overdispersion centered on 0.8
  n1 = 150,
  direction = "less",
  plot = TRUE
)
#> [1] 0.6308077
```

![](count_files/figure-html/unnamed-chunk-6-1.png)

Notice how uncertainty in `mean2` and `dispersion` causes the success
threshold to vary. Read more about [the interpretation of {pos}
plots](https://novonordisk-opensource.github.io/pos/articles/plotting.md).

[`RBesT`](https://opensource.nibr.com/RBesT/) mixtures are accepted too,
so meta-analytic-predictive (MAP) priors from
[`RBesT::gMAP()`](https://opensource.nibr.com/RBesT/reference/gMAP.html)
can be plugged in directly. Here a robust mixture on the effect (80%
informative, 20% vague) and a gamma prior on the group 2 rate:

``` r

pos::negbin_rr_sim(
  effect = RBesT::mixnorm(inf = c(0.8, log(0.7), 0.15), rob = c(0.2, 0, 0.5), sigma = 1),
  mean2 = RBesT::mixgamma(c(1, 32, 20)),  # shape 32, rate 20, i.e., mean 1.6
  dispersion = 0.8,
  n1 = 150,
  direction = "less"
)
#> [1] 0.5647181
```

The vague component pulls PoS down. See [Simulation and
priors](https://novonordisk-opensource.github.io/pos/articles/simulation.md)
for more.

## Rate difference

[`pos::negbin_rd()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rd.md)
tests the absolute difference in rates. Here, the expected reduction
from 1.6 to 1.1 events:

``` r

pos::negbin_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.6, dispersion = 0.8, n1 = 150, direction = "less")
#> [1] 0.6627795
```

It requires `mean1 = mean2 + effect > 0`.

## One-sample tests

Set `n2 = Inf` to compare against a known rate, e.g. a historical event
rate. An infinite group 2 has no sampling error, so `mean2` acts as a
known point value and `effect` is group 1’s log rate ratio relative to
it:

``` r

pos::negbin_rr(effect = log(0.7), effect_sd = 0.15, mean2 = 1.6, dispersion = 0.8, n1 = 100, n2 = Inf, direction = "less")
#> [1] 0.6956717
```

## Sample size

``` r

pos::negbin_rr_n(effect = log(0.7), effect_sd = 0.15, mean2 = 1.6, dispersion = 0.8, pos = 0.8, direction = "less")
#> [1] 290.0437
```

See [Sample
size](https://novonordisk-opensource.github.io/pos/articles/sample-size.md).
Derivations of the standard errors are in
[Mathematics](https://novonordisk-opensource.github.io/pos/articles/mathematics.html#negative_binomial_rate_ratio).
