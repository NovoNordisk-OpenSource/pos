# Joint Probability of Success across multiple correlated tests

Computes the joint Probability of Success (PoS), i.e., the probability
that **all** success criteria are met across multiple units. Each unit
is one test, specified by a per-unit function: a family function such as
[`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md),
[`negbin_rr()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md),
or
[`binom_or()`](https://novonordisk-opensource.github.io/pos/reference/binom_or.md),
and units may use different families.

## Usage

``` r
joint(
  studies,
  cor_estimate = NULL,
  cor_effect = NULL,
  cor_study = NULL,
  output = c("pos", "units")
)

joint_sim(
  studies,
  cor_estimate = NULL,
  cor_effect = NULL,
  cor_study = NULL,
  ndraws = 1e+05,
  output = c("pos", "draws", "draws_long", "units")
)
```

## Arguments

- studies:

  A named list of studies. Each study is itself a named list of
  endpoints. Each endpoint (a unit) is a list with a closed-form
  per-unit function `fn` (e.g.
  [`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md),
  [`binom_or()`](https://novonordisk-opensource.github.io/pos/reference/binom_or.md),
  [`negbin_rr()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md),
  [`surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md);
  not `*_sim()`), `effect`, `effect_sd` (`0` for a known effect),
  `direction`, and the family's parameters (plus optional `n2`, `alpha`,
  `null_value`, `crit_value`). Endpoint names are matched to
  `cor_estimate`; study names to `cor_study`. In `joint_sim()` there is
  no `effect_sd`; instead any endpoint parameter (including `effect`)
  may be a `distributional` or `RBesT::mix*()` object encoding
  uncertainty. A bayesmeta fit may be supplied as `effect`; its
  posterior predictive distribution for a new study is used
  (`predict = TRUE`).

  An endpoint may also set `invert = TRUE` so that the opposite side of
  its success threshold (the other half-line) counts as success. This
  gives the probability of a specific outcome pattern, e.g. "unit A
  succeeds but unit B fails". It requires `crit_value = null_value`.

- cor_estimate:

  Sampling correlation between the estimates of different endpoints in
  the same study, arising because they are computed from the same data.
  Either a scalar in \[-1, 1\] (applied to all distinct endpoint pairs)
  or a correlation matrix with `dimnames` matching the endpoint names.
  Correlation applies to the Wald scale, regardless of `direction` (see
  Details). It has no default: it must be given when a study has two or
  more endpoints, and is ignored otherwise. See Details for how to
  choose a value.

- cor_effect:

  Prior correlation between the true effects on different endpoints.
  Same format and scale as `cor_estimate`. It has no default: it must be
  given when two different endpoints both have an uncertain effect
  (`effect_sd > 0`, or a `distributional` `effect` in `joint_sim()`),
  and is ignored otherwise. See Details for how to choose a value.

- cor_study:

  Prior correlation between the true effects in different studies.
  Either a scalar in \[-1, 1\] or a correlation matrix with `dimnames`
  matching the study names. `1` is a fully shared effect (no
  between-study heterogeneity). `cor_study` must be given when two
  studies both have an uncertain effect, and is ignored otherwise. See
  Details for how to choose a value.

- output:

  What to return:

  - `"pos"` (default): the joint PoS.

  - `"units"`: the PoS of each unit, study and endpoint on its own (see
    Value).

  - `"draws"` (`joint_sim()` only): a wide data frame with one row per
    draw, one column per endpoint (the simulated estimate) and a logical
    `success` column.

  - `"draws_long"` (`joint_sim()` only): a tidy long data frame (see
    Details).

- ndraws:

  Number of Monte Carlo draws. With `output = "units"`, each part is
  simulated with `ndraws` draws.

## Value

- `output = "pos"`: the joint PoS as a scalar numeric in \[0, 1\].

- `output = "units"`: a data frame with one row per unit and the columns
  `study`, `endpoint`, and three views of the PoS. Each is computed by
  `joint()` or `joint_sim()` on part of `studies`, so it helps identify
  the bottleneck:

  - `pos`: the PoS of the unit alone. For `invert = TRUE` units this is
    the probability of *not* succeeding.

  - `pos_study`: the joint PoS of all endpoints in the unit's study,
    using `cor_estimate` and `cor_effect`. Repeated for each unit in the
    study.

  - `pos_endpoint`: the joint PoS of the unit's endpoint in all studies
    that include it (ragged designs are handled), using `cor_study`.
    Repeated for each unit with the endpoint.

- `output = "draws"` or `"draws_long"`: a data frame of simulated draws.

`joint_sim()` drops draws with impossible parameters in any unit (e.g.
`prob1` outside (0, 1) for
[`binom_rd()`](https://novonordisk-opensource.github.io/pos/reference/binom_rd.md))
with a warning, which is equivalent to truncating the prior. In the
draws output, they have `success = NA`.

## Details

Units are given as a two-level nested list. The levels are named after
the typical application: the outer level is studies and the inner level
is endpoints within a study. Studies may be **ragged** (different
endpoints per study, some shared). Three correlations are supported:
between the *estimates* of units in the same study (`cor_estimate`),
between the *true effects* of different endpoints (`cor_effect`), and
between the true effects in different studies (`cor_study`).

**Model.** Every unit reduces to a Wald estimator on the Wald scale
(e.g. mean difference, log-OR, risk difference, log-HR): for study \\s\\
and endpoint \\e\\ the estimate is \$\$\hat\theta\_{s,e} =
\theta\_{s,e} + \varepsilon\_{s,e},\$\$ where \\\theta\_{s,e}\\ is the
true effect and \\\varepsilon\_{s,e}\\ is the sampling error, and
success is a half-line \\\\\hat\theta\_{s,e} \< c\_{s,e}\\\\ or
\\\\\hat\theta\_{s,e} \> c\_{s,e}\\\\, where the success threshold
\\c\_{s,e}\\ is the strictest of the two criteria, `crit_alpha`
(significance) and `crit_value` (relevance). Each family function
computes it from its Wald SE.

Stacking all present \\(s,e)\\ units, \\\hat\theta\\ is multivariate
normal with mean \\\delta\\ (the assumed `effect` per unit) and
covariance \$\$\Sigma = \Sigma\_{\text{prior}} +
\Sigma\_{\text{samp}}.\$\$

- **Sampling** (estimation noise, shared data within a study):
  \\\Sigma\_{\text{samp}}\[(s,e),(s',e')\] =
  \mathrm{SE}\_{s,e}\\\mathrm{SE}\_{s',e'}\\ R^{\text{est}}\_{e,e'}\\
  when \\s=s'\\ and \\0\\ across studies (independent data), where
  \\R^{\text{est}}\\ is `cor_estimate`.

- **Prior** (parameter uncertainty, a separable structure):
  \\\Sigma\_{\text{prior}}\[(s,e),(s',e')\] =
  \sigma\_{\mathrm{eff},s,e}\\\sigma\_{\mathrm{eff},s',e'}\\
  R^{\text{eff}}\_{e,e'}\\R^{\text{st}}\_{s,s'}\\, where
  \\\sigma\_{\mathrm{eff}}\\ is `effect_sd`, \\R^{\text{eff}}\\ is the
  correlation between the true effects on different endpoints
  (`cor_effect`) and \\R^{\text{st}}\\ is the cross-study correlation
  (`cor_study`).

The diagonal is \\\sigma\_{\mathrm{eff}}^2 + \mathrm{SE}^2 =
\sigma\_{\mathrm{pred}}^2\\, the squared predictive SD (`sd_pred`) of
the family functions, so a single unit reproduces its per-unit function,
e.g.
[`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md).
The joint PoS is the multivariate-normal orthant probability
\\P(\hat\theta \in \text{success region})\\.

**Correlations are on the Wald scale.** All three correlations apply to
the estimates and effects as they are entered (e.g. mean difference,
log-RR, log-OR), so `direction` plays no role. A positive correlation
means that a higher value on one endpoint goes with a higher value on
the other - it does not "know" about a direction of benefit. A scalar
like `cor_effect = 0.5` applies the same value to every pair.

**`cor_estimate` versus `cor_effect`.** These answer different
questions. `cor_estimate` is about *sampling*: given the true effects,
how strongly do the two estimates move together because they are
computed from the same data (e.g. the same participants)? `cor_effect`
is about the *true effects*: if the true effect on one endpoint is
larger than assumed, is the true effect on the other also larger than
assumed?

- `cor_estimate` can be estimated from earlier data: bootstrap the
  observations, compute both estimates in each resample and correlate
  them. A quick approximation is the within-group (residual) correlation
  of the two measured variables; for mean differences, it equals the
  sampling correlation. Do not pool groups, since the group difference
  itself induces correlation.

- `cor_effect = cor_estimate` is a good starting point when `effect` and
  `effect_sd` are the estimates and standard errors from one earlier
  study, because the prior uncertainty is then that study's sampling
  error. Otherwise, move it further from `0` (towards `1`, or `-1` for
  endpoints with opposite directions) when the endpoints reflect the
  same mechanism, so the true effects are larger or smaller than assumed
  on all of them together. Keep it near `0` when the effects are
  unrelated.

**`cor_study` as a variance ratio.** For a shared endpoint across
studies, writing the true effect as a shared latent mean plus
between-study heterogeneity, `cor_study` equals the intraclass ratio
\\V\_{\text{shared}} / (V\_{\text{shared}} + \tau^2\_{\text{het}})\\. So
`cor_study = 1` is a fully shared effect (no heterogeneity),
`cor_study = 0` is independent effects, and an intermediate value is
partial heterogeneity. Put the full prior SD of each study's true
effect, \\\sqrt{V\_{\text{shared}} + \tau^2}\\, into `effect_sd` and
pass the ratio as `cor_study`. For a bayesmeta fit, this is
`fit$summary["sd", "mu"]^2 / fit$summary["sd", "theta"]^2`: two new
studies share the overall effect but not their deviations from it, so
`cor_study = 1` would overstate the joint PoS.

**Evaluation.** The joint PoS is the multivariate-normal orthant
probability, evaluated with
[`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html).
With 3 or more units this uses randomized quasi-Monte Carlo with an
error of about 1e-4; call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first for exactly
reproducible results. Each unit's SE is evaluated at the assumed
`effect` (the plug-in approximation of the family functions). Note that
even though effects may be marginally normal, their joint distribution
is not necessarily multivariate normal, so this is an additional
assumption.

For distributional priors and to avoid the plug-in (Jensen) bias, use
the Monte Carlo `joint_sim()`.

Each draw simulates all units: true effects are drawn from their priors
and correlated across endpoints/studies with a **Gaussian copula** (a
latent normal with the prior correlation `cor_effect * cor_study`,
mapped through each unit's marginal `effect` prior); other parameters
are drawn independently per unit. Each unit's Wald `se` and success
threshold are recomputed per draw, a correlated sampling error is added
(within-study correlation `cor_estimate`, independent across studies),
and the joint success indicator (all criteria met) is averaged.

Recomputing `se` and the success threshold per draw removes the plug-in
(Jensen) bias of `joint()`, matching the family `*_sim()` functions.
With Gaussian priors (`dist_normal(effect, effect_sd)`) it reproduces
`joint()` up to Monte Carlo error when the SE does not depend on the
effect
([`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md),
[`surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)).
For the other families the two differ by the plug-in bias, which can
reach a few percentage points, as in the family functions. The
correlations act on the latent Gaussian scale, so for strongly
non-Gaussian priors they approximate the marginal correlation.

With `output = "draws_long"` the draws are returned in tidy long form:
one row per draw \\\times\\ endpoint \\\times\\ quantity, with columns
`draw`, `study`, `endpoint`, `variable`, `value`, `met` (did this
endpoint meet its success threshold?) and `success` (did all endpoints
succeed?). The `variable` column holds each endpoint's drawn `effect`,
any other parameter that varies across draws (i.e. given a
`distributional` prior), and the per-draw `se`, `crit_alpha`,
`threshold` and `estimate`. This supports common diagnostics: finding
which inputs drive the joint PoS (relate `value` to `success` for a
chosen `variable`), per-endpoint marginal PoS (`mean(met)` by endpoint),
spotting the endpoint that fails most often, faceted plots of the
simulated estimates, and pivoting back to wide form. Constant inputs
(e.g. a fixed `n1`) are omitted to keep the table focused on what
varies.

## Functions

- `joint_sim()`: Monte Carlo joint PoS; endpoint parameters may be
  distributional or `RBesT::mix*()` objects, and `effect` a bayesmeta
  fit (no `effect_sd`). See
  [`normal_diff_sim()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md)
  for the simulation approach.

## See also

[`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md),
[`binom_or()`](https://novonordisk-opensource.github.io/pos/reference/binom_or.md),
[`negbin_rr()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md),
[`surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)

## Examples

``` r
# 1) Multiple studies, one shared (normal) primary endpoint, fully shared effect
studies1 = list(
  study_a = list(primary = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.1, resid_sd = 1,
                                n1 = 200, direction = "greater")),
  study_b = list(primary = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.1, resid_sd = 1,
                                n1 = 150, direction = "greater")),
  study_c = list(primary = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.1, resid_sd = 1,
                                n1 = 300, direction = "greater"))
)
pos::joint(studies1, cor_study = 1)
#> [1] 0.8155448

# 2) Single study, three correlated endpoints from different families.
#    Each endpoint can carry its own success criteria: here `cont` adds a
#    relevance criterion (`crit_value`), `count` uses a non-inferiority margin
#    (`null_value`), and `bin` uses both.
studies2 = list(
  study_a = list(
    cont  = list(fn = pos::normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1,
                 n1 = 300, direction = "greater", crit_value = 0.1),
    count = list(fn = pos::negbin_rr,
                 effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
                 n1 = 300, direction = "less", null_value = log(1.25)),
    bin   = list(fn = pos::binom_or, effect = log(1.5), effect_sd = 0.20, prob2 = 0.3,
                 n1 = 600, direction = "greater", null_value = log(1.1), crit_value = log(1.2))
  )
)
# Correlations are on the Wald scale. `count` improves downwards (log-RR < 0),
# so its correlations with the other two endpoints are negative.
signs2 = c(cont = 1, count = -1, bin = 1)
cor_estimate2 = 0.5 * outer(signs2, signs2); diag(cor_estimate2) = 1
cor_effect2 = 0.8 * outer(signs2, signs2); diag(cor_effect2) = 1  # 0.8: largely shared mechanism
pos::joint(studies2, cor_estimate = cor_estimate2, cor_effect = cor_effect2)
#> [1] 0.5927088

# 3) Ragged: two studies sharing a primary endpoint, each with its own secondary.
#    Criteria vary per endpoint - the shared primary uses a different `crit_value`
#    in each study, `responder` sets only `null_value`, and `count` sets both.
set.seed(42)  # Reproducible results with 3 or more units (endpoints across studies)
studies3 = list(
  study_a = list(
    primary   = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.10, resid_sd = 1,
                     n1 = 200, direction = "greater", crit_value = 0.2),
    responder = list(fn = pos::binom_or, effect = log(2.0), effect_sd = 0.20, prob2 = 0.2,
                     n1 = 400, direction = "greater", null_value = log(1.1))
  ),
  study_b = list(
    primary = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.10, resid_sd = 1,
                   n1 = 150, direction = "greater", crit_value = 0.1),
    count   = list(fn = pos::negbin_rr,
                   effect = log(0.8), effect_sd = 0.15, mean2 = 1.0, dispersion = 0.4,
                   n1 = 150, direction = "less", null_value = log(1.25), crit_value = log(0.95))
  )
)
signs3 = c(primary = 1, responder = 1, count = -1)  # `count` improves downwards
cor_estimate3 = 0.3 * outer(signs3, signs3); diag(cor_estimate3) = 1
cor_effect3 = 0.8 * outer(signs3, signs3); diag(cor_effect3) = 1
pos::joint(studies3, cor_estimate = cor_estimate3, cor_effect = cor_effect3, cor_study = 0.8)
#> [1] 0.6355308

# 4) Outcome pattern: probability that study A succeeds but replicate study B fails
trial = list(fn = pos::normal_diff, effect = 0.25, effect_sd = 0.1, resid_sd = 1,
             n1 = 250, direction = "greater")
pos::joint(list(study_a = list(primary = trial),
                study_b = list(primary = c(trial, invert = TRUE))),
           cor_study = 1)
#> [1] 0.1319992

# 5) PoS of each unit, study and endpoint in 3), to find the bottleneck
pos::joint(studies3, cor_estimate = cor_estimate3, cor_effect = cor_effect3, cor_study = 0.8,
           output = "units")
#>     study  endpoint       pos pos_study pos_endpoint
#> 1 study_a   primary 0.9213504 0.8180023    0.8185485
#> 2 study_a responder 0.8575373 0.8180023    0.8575373
#> 3 study_b   primary 0.8722353 0.7299001    0.8185485
#> 4 study_b     count 0.7898710 0.7299001    0.7898710
library(distributional)
set.seed(42)

# Two correlated endpoints in one study, with distributional priors
studies = list(study_a = list(
  cont = list(fn = pos::normal_diff, effect = dist_normal(0.4, 0.1), resid_sd = 1,
              n1 = 300, direction = "greater"),
  bin  = list(fn = pos::binom_or,    effect = dist_normal(log(1.6), 0.2), prob2 = dist_beta(3, 7),
              n1 = 300, direction = "greater")
))
cor_e = matrix(c(1, 0.4, 0.4, 1), 2, 2, dimnames = list(c("cont", "bin"), c("cont", "bin")))
pos::joint_sim(studies, cor_estimate = cor_e, cor_effect = 0.8, ndraws = 1e5)
#> [1] 0.64608

# With Gaussian priors it agrees with the closed-form joint()
studies_g = list(study_a = list(
  cont = list(fn = pos::normal_diff, effect = dist_normal(0.4, 0.1), resid_sd = 1,
              n1 = 300, direction = "greater"),
  bin  = list(fn = pos::binom_or,    effect = dist_normal(log(1.6), 0.2), prob2 = 0.3,
              n1 = 300, direction = "greater")
))
pos::joint_sim(studies_g, cor_estimate = cor_e, cor_effect = 0.8, ndraws = 1e5)
#> [1] 0.68561
pos::joint(list(study_a = list(
  cont = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.1, resid_sd = 1,
              n1 = 300, direction = "greater"),
  bin  = list(fn = pos::binom_or,    effect = log(1.6), effect_sd = 0.2, prob2 = 0.3,
              n1 = 300, direction = "greater")
)), cor_estimate = cor_e, cor_effect = 0.8)
#> [1] 0.6879657

# Long-format draws for diagnostics: which inputs drive the joint PoS?
d = pos::joint_sim(studies, cor_estimate = cor_e, cor_effect = 0.8, ndraws = 1e4,
                  output = "draws_long")
head(d)
#>   draw   study endpoint variable     value  met success
#> 1    1 study_a     cont   effect 0.2375549 TRUE   FALSE
#> 2    2 study_a     cont   effect 0.2909007 TRUE   FALSE
#> 3    3 study_a     cont   effect 0.3661537 TRUE    TRUE
#> 4    4 study_a     cont   effect 0.5217499 TRUE    TRUE
#> 5    5 study_a     cont   effect 0.6177163 TRUE    TRUE
#> 6    6 study_a     cont   effect 0.4754067 TRUE    TRUE

# Mean drawn effect by joint outcome, per endpoint (a simple driver check):
eff = d[d$variable == "effect", ]
aggregate(value ~ study + endpoint + success, data = eff, FUN = mean)
#>     study endpoint success     value
#> 1 study_a      bin   FALSE 0.3175625
#> 2 study_a     cont   FALSE 0.3356633
#> 3 study_a      bin    TRUE 0.5512321
#> 4 study_a     cont    TRUE 0.4329939

# Marginal PoS per endpoint (average of `met`, the per-endpoint success):
aggregate(met ~ study + endpoint, data = eff, FUN = mean)
#>     study endpoint    met
#> 1 study_a      bin 0.6511
#> 2 study_a     cont 0.9674

# PoS per unit, per study and per endpoint
pos::joint_sim(studies, cor_estimate = cor_e, cor_effect = 0.8, ndraws = 1e4, output = "units")
#>     study endpoint    pos pos_study pos_endpoint
#> 1 study_a     cont 0.9675    0.6442       0.9692
#> 2 study_a      bin 0.6421    0.6442       0.6511
```
