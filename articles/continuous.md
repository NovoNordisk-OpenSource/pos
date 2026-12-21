# Continuous outcomes

[`pos::normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md)
computes the Probability of Success (PoS) for a difference between two
means. It uses a z-test, i.e., treats `resid_sd` as known. This
approximates the t-test, ANCOVA, and any other analysis whose estimate
is an (approximately) normal mean difference, e.g. a contrast at a visit
in an MMRM. The approximation is slightly optimistic for small samples
(see [Validation against other
packages](https://novonordisk-opensource.github.io/pos/articles/validation.md)).

## A first example

Say that a pilot study estimated an improvement of 2 points on a symptom
score with a standard error (SE) of 1, and that the residual SD is 3.
What is the probability that a new trial with 100 participants per arm
will be significant?

``` r

pos::normal_diff(
  effect = 2, effect_sd = 1,  # Normal(2, 1) prior on the true mean difference
  resid_sd = 3,               # Residual SD
  n1 = 100,                   # n2 = n1 by default
  direction = "greater",
  plot = TRUE
)
#> [1] 0.8589587
```

![](continuous_files/figure-html/unnamed-chunk-2-1.png)

Success is one-sided significance at `alpha = 0.025` (the default) in
the `"greater"` direction. Ignoring the uncertainty about the true
effect (`effect_sd = 0`) gives classical power, which is considerably
more optimistic:

``` r

pos::normal_diff(effect = 2, effect_sd = 0, resid_sd = 3, n1 = 100, direction = "greater")
#> [1] 0.9970571
```

See [Defining
success](https://novonordisk-opensource.github.io/pos/articles/success.md)
for non-inferiority, relevance criteria, and other criteria.

## ANCOVA

Adjusting for a baseline covariate with correlation `rho` to the
endpoint reduces the residual SD to `resid_sd * sqrt(1 - rho^2)`. Here
for a few plausible correlations:

``` r

rho = c(0, 0.3, 0.5, 0.7)
pos::normal_diff(effect = 2, effect_sd = 1, resid_sd = 3 * sqrt(1 - rho^2), n1 = 100, direction = "greater")
#> [1] 0.8589587 0.8683482 0.8851902 0.9108078
```

The gains are modest because PoS can never exceed the prior probability
that the true effect is beneficial, here `pnorm(2 / 1)` = 0.977. A
smaller standard error only moves PoS closer to that ceiling.

If you have the SE of an adjusted difference from a previous analysis
(e.g. from [`emmeans`](https://rvlenth.github.io/emmeans/)),
back-calculate the residual SD as `resid_sd = se / sqrt(1/n1 + 1/n2)`
using that study’s sample sizes:

``` r

se_old = 0.45  # SE of the adjusted mean difference in an earlier 80 vs. 80 study
resid_sd = se_old / sqrt(1 / 80 + 1 / 80)
resid_sd
#> [1] 2.84605
```

## One-sample and paired designs

Set `n2 = Inf` for a one-sample test. An infinite group 2 has no
sampling error, so it acts as a known point value. `effect` is then
group 1’s difference from that value, tested against `null_value`.

``` r

pos::normal_diff(effect = 2, effect_sd = 1, resid_sd = 3, n1 = 50, n2 = Inf, direction = "greater")
#> [1] 0.8589587
```

`resid_sd` is the residual SD, so it is the SD of the within-participant
differences in a paired design (e.g. before/after measurements or a
crossover). This makes it easy to use a previous regression for both the
prior and `resid_sd`. For example, an intercept-only model on the
differences, `fit = lm(change ~ 1)`, gives `effect` and `effect_sd` from
`coef(summary(fit))` and `resid_sd` from `sigma(fit)`.

## Lower is better

If a decrease is beneficial (e.g. blood pressure or pain), give a
negative `effect` and set `direction = "less"`:

``` r

pos::normal_diff(effect = -4, effect_sd = 2, resid_sd = 10, n1 = 100, direction = "less", plot = TRUE)
#> [1] 0.6919578
```

![](continuous_files/figure-html/unnamed-chunk-7-1.png)

## Uncertain nuisance parameters

[`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md)
treats `resid_sd` and `n1` as known.
[`pos::normal_diff_sim()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md)
lets you put a prior on any parameter. Below, `resid_sd` is uncertain
(log-normal prior centered on 3) and recruitment is expected to land
anywhere between 80 and 120 per arm:

``` r

library(distributional)
pos::normal_diff_sim(
  effect = dist_normal(2, 1),
  resid_sd = dist_lognormal(log(3), 0.2),
  n1 = dist_uniform(80, 120),
  direction = "greater",
  plot = TRUE
)
#> [1] 0.8483539
```

![](continuous_files/figure-html/unnamed-chunk-8-1.png)

The threshold depends on `n1` and `resid_sd`, so it is no longer a
vertical line. Read more about the interpretation of the plots in
[Plotting](https://novonordisk-opensource.github.io/pos/articles/plotting.md).
Read more about what you can do with [Simulation and
priors](https://novonordisk-opensource.github.io/pos/articles/simulation.md).

## Sample size

[`pos::normal_diff_n()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md)
returns the `n1` that achieves a target PoS. Below for equal and 2:1
allocation (`n2 = n1/2`):

``` r

pos::normal_diff_n(effect = 2, effect_sd = 1, resid_sd = 3, pos = 0.8, direction = "greater")
#> [1] 63.19588
pos::normal_diff_n(effect = 2, effect_sd = 1, resid_sd = 3, pos = 0.8, n2 = \(n1) n1 / 2, direction = "greater")
#> [1] 94.79382
```

Read more in [Sample
size](https://novonordisk-opensource.github.io/pos/articles/sample-size.md).
The derivation of the standard error is in
[Mathematics](https://novonordisk-opensource.github.io/pos/articles/mathematics.html#normal_mean_difference).
