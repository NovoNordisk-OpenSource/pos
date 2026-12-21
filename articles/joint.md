# Joint PoS across studies and endpoints

Success often requires more than one thing to go well: two replicate
trials, a primary and a key secondary endpoint, or efficacy together
with acceptable safety.
[`pos::joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
computes the joint Probability of Success (PoS), i.e., the probability
that **all** criteria are met, while accounting for correlations.

Studies and endpoints are specified as a nested list. Each endpoint is a
list with a closed-form family function `fn`
(e.g. [`pos::normal_diff`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md))
and its arguments:

``` r

list(
  study_a = list(
    endpoint_1 = list(fn = pos::normal_diff, effect = ..., effect_sd = ..., ...),
    endpoint_2 = list(fn = pos::binom_or, ...)
  ),
  study_b = list(...)
)
```

## Two replicate trials

Regulators often require two successful trials. Let’s say they have
identical designs:

``` r

# Set up trials
trial = list(fn = pos::normal_diff, effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 250, direction = "greater")
studies = list(
  study_a = list(primary = trial),
  study_b = list(primary = trial)
)

# Assuming cor_study = 1, i.e., studies measure the same effect.
pos::joint(studies, cor_study = 1)

# Independent true effects (cor_study = 0): same as multiplying the PoS of each study
pos::joint(studies, cor_study = 0)
pos::normal_diff(effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 250, direction = "greater")^2
#> [1] 0.7259756
#> [1] 0.6784251
#> [1] 0.6784251
```

The joint PoS is higher than the squared PoS, because both trials
estimate the same true effect: if it is large, both are likely to
succeed. `cor_study` sets how much the true effect is shared across
studies. `cor_study = 1` is a fully shared effect, while `cor_study = 0`
gives independent effects, e.g. in different populations. It has no
default, since it can change the joint PoS considerably. See
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
for more about choosing correlations.

Let’s evaluate joint PoS for various `cor_study`:

``` r

cor_study = seq(-1, 1, by = 0.1)
pos_joint = sapply(cor_study, \(r) pos::joint(studies, cor_study = r))
plot(pos_joint ~ cor_study, type = "l"); grid()
```

![](joint_files/figure-html/unnamed-chunk-3-1.png)

To choose the sample sizes of two studies with different designs, see
[Sample
size](https://novonordisk-opensource.github.io/pos/articles/sample-size.html#two-studies).

## Multiple endpoints in one study

Endpoints can come from different families. Because every estimate is
approximately normal (Wald),
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
models the estimates as multivariate normal and applies each endpoint’s
success threshold. Two correlations are needed:

- `cor_estimate`: correlation between the *estimates*, because they are
  measured on the same participants. Estimate it from participant-level
  data from earlier studies.
- `cor_effect`: correlation between the *true effects*. If the treatment
  truly works better than expected on one endpoint, does it on the other
  too? Use a high value when the endpoints reflect the same mechanism.
  Use zero if the mechanisms differ. The estimates can still be
  correlated through `cor_estimate`.

**Correlations are on the Wald scale**, irrespective of `direction`.
Below, we assume larger benefits tend to occur together. Since only
`count` improves downwards (rate ratio \< 1), we specify negative
correlations with it.

``` r

# Specify endpoints
studies = list(
  study_a = list(
    cont  = list(fn = pos::normal_diff, effect = 0.3,      effect_sd = 0.10, resid_sd = 1, n1 = 300, direction = "greater"),
    count = list(fn = pos::negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "less"),
    bin   = list(fn = pos::binom_or,    effect = log(1.5), effect_sd = 0.20, prob2 = 0.3, n1 = 300, direction = "greater")
  )
)

# Specify correlations
signs = c(cont = 1, count = -1, bin = 1)
cor_effect = 0.8 * outer(signs, signs); diag(cor_effect) = 1
cor_estimate = 0.5 * outer(signs, signs); diag(cor_estimate) = 1
cor_estimate
#>       cont count  bin
#> cont   1.0  -0.5  0.5
#> count -0.5   1.0 -0.5
#> bin    0.5  -0.5  1.0

# Calculate joint pos
pos::joint(studies, cor_estimate = cor_estimate, cor_effect = cor_effect)
#> [1] 0.4510052
```

`output = "units"` shows the PoS of each endpoint and study alone, which
helps identify the bottleneck:

``` r

pos::joint(studies, cor_estimate = cor_estimate, cor_effect = cor_effect, output = "units")
#>     study endpoint       pos pos_study pos_endpoint
#> 1 study_a     cont 0.8608619 0.4510036    0.8608619
#> 2 study_a    count 0.5693026 0.4510036    0.5693026
#> 3 study_a      bin 0.5996676 0.4510036    0.5996676
```

See
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
for advice on choosing `cor_estimate` and `cor_effect`.

## Flexible criteria: Efficacy and safety

A safety endpoint is naturally a non-inferiority criterion: the upper
confidence bound must exclude unacceptable harm. Here, efficacy must
succeed *and* the rate of adverse events must not be more than 30%
higher than on control:

``` r

studies = list(study_a = list(
  efficacy = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.10, resid_sd = 1, n1 = 300, direction = "greater"),
  safety   = list(fn = pos::negbin_rr, effect = log(1.1), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 300,
                  direction = "less",
                  null_value = log(1.3))
))
pos::joint(studies, cor_estimate = 0, cor_effect = 0)  # Efficacy and safety assumed unrelated
#> [1] 0.4512367
```

## Ragged endpoints across multiple studies

Studies can have different “ragged” endpoints (`responder` and `count`
below). Below, two studies share a primary endpoint, and each has its
own key secondary endpoint. Each endpoint can have its own success
criteria. Across studies, the prior correlation is `cor_study` for the
same endpoint and `cor_study * cor_effect` for different endpoints.

``` r

# Specify studies and endpoints
studies = list(
  study_a = list(
    primary   = list(fn = pos::normal_diff, effect = 0.4,      effect_sd = 0.10, resid_sd = 1,   n1 = 200, direction = "greater", crit_value = 0.2),
    responder = list(fn = pos::binom_or,    effect = log(1.8), effect_sd = 0.20, prob2 = 0.2, n1 = 200, direction = "greater")
  ),
  study_b = list(
    primary = list(fn = pos::normal_diff, effect = 0.4,      effect_sd = 0.10, resid_sd = 1,   n1 = 150, direction = "greater"),
    count   = list(fn = pos::negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.0, dispersion = 0.4, n1 = 150, direction = "less")
  )
)

# Specify correlations
signs = c(primary = 1, responder = 1, count = -1)
cor_estimate = 0.3 * outer(signs, signs); diag(cor_estimate) = 1
cor_effect = 0.8 * outer(signs, signs); diag(cor_effect) = 1

# Calculate pos
pos::joint(studies, cor_estimate = cor_estimate, cor_effect = cor_effect, cor_study = 0.8)
#> [1] 0.2904439
```

## Specific outcome patterns

Set `invert = TRUE` on an endpoint to count failure as success. This can
be useful to assess the probability of specific success/failure
patterns, e.g. a “split result” where one trial succeeds and the other
fails:

``` r

trial = list(fn = pos::normal_diff, effect = 0.25, effect_sd = 0.1, resid_sd = 1, n1 = 250, direction = "greater")
succeed = list(primary = trial)
fail = list(primary = c(trial, invert = TRUE))

# Both succeed
pos::joint(list(study_a = succeed, study_b = succeed), cor_study = 1)
#> [1] 0.5791508

# Only A succeeds
pos::joint(list(study_a = succeed, study_b = fail), cor_study = 1)
#> [1] 0.1319992

# Both fail
pos::joint(list(study_a = fail, study_b = fail), cor_study = 1)
#> [1] 0.1568508
```

## Simulation: flexible uncertainty and drivers

[`pos::joint_sim()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
is the Monte Carlo counterpart. Parameters can have priors (instead of
`effect_sd`), and true effects are correlated across endpoints and
studies via a Gaussian copula. It also avoids the plug-in approximation
(see [Simulation and
priors](https://novonordisk-opensource.github.io/pos/articles/simulation.md)):

``` r

library(distributional)
studies_sim = list(
  study_a = list(
    cont = list(fn = pos::normal_diff, effect = dist_normal(0.4, 0.1),      resid_sd = 1,               n1 = 300, direction = "greater"),
    bin  = list(fn = pos::binom_or,    effect = dist_normal(log(1.6), 0.2), prob2 = dist_beta(30, 70), n1 = 300, direction = "greater")
  )
)
pos::joint_sim(studies_sim, cor_estimate = 0.4, cor_effect = 0.8)
#> [1] 0.68288
```

`output = "draws_long"` returns one row per draw, endpoint, and
quantity. `met` is whether that endpoint met its success threshold, and
`success` is whether everything succeeded:

``` r

draws = pos::joint_sim(studies_sim, cor_estimate = 0.4, cor_effect = 0.8, ndraws = 1e4, output = "draws_long")
head(draws)
#>   draw   study endpoint variable     value  met success
#> 1    1 study_a     cont   effect 0.3663842 TRUE    TRUE
#> 2    2 study_a     cont   effect 0.3696172 TRUE   FALSE
#> 3    3 study_a     cont   effect 0.4832686 TRUE    TRUE
#> 4    4 study_a     cont   effect 0.4094336 TRUE    TRUE
#> 5    5 study_a     cont   effect 0.5510424 TRUE    TRUE
#> 6    6 study_a     cont   effect 0.4226119 TRUE    TRUE

# Marginal PoS per endpoint
eff = draws[draws$variable == "effect", ]
aggregate(met ~ study + endpoint, data = eff, FUN = mean)
#>     study endpoint    met
#> 1 study_a      bin 0.6855
#> 2 study_a     cont 0.9648

# Which true effects lead to joint success?
aggregate(value ~ endpoint + success, data = eff, FUN = mean)
#>   endpoint success     value
#> 1      bin   FALSE 0.2971764
#> 2     cont   FALSE 0.3288642
#> 3      bin    TRUE 0.5507477
#> 4     cont    TRUE 0.4335053
```

Read more about the underlying multivariate model:
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md).
