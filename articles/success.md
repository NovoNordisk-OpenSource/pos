# Defining success

In {pos}, success is when the observed effect estimate lands on the
success side of the *success threshold*. The Probability of Success
(PoS) is the probability of that. The success threshold is the strictest
of two criteria:

- **Significance criterion**: the estimate must exceed
  `crit_alpha = null_value + z * se` (with `z = qnorm(1 - alpha)` and
  `se` the standard error).
- **Relevance criterion**: the estimate must exceed `crit_value`.

For `direction = "less"`, swap “exceed” for “fall below” and use
`crit_alpha = null_value - z * se`. The same arguments work for all
families. Below we use
[`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md)
throughout.

## Power, assurance, and PoS

With `effect_sd = 0`, the true effect is assumed known and PoS is
*power*, i.e., the probability of success given known parameters under
whichever criteria are active. With significance as the only criterion
(the default), this is classical power. With `effect_sd > 0`, PoS is
power averaged over the uncertainty in the true effect. PoS is also
called *assurance* [(O’Hagan et al.,
2005)](https://doi.org/10.1002/pst.175).

The prior is a *design prior*: it only describes what you believe about
the true effect when planning. The planned analysis is still a
frequentist Wald test with no analysis prior.

The two can differ substantially. Power that ignores uncertainty about
the true effect is often optimistic:

``` r

pos::normal_diff(effect = 0.4, effect_sd = 0, resid_sd = 1, n1 = 100, direction = "greater")    # Power
#> [1] 0.8074296
pos::normal_diff(effect = 0.4, effect_sd = 0.2, resid_sd = 1, n1 = 100, direction = "greater")  # PoS / assurance
#> [1] 0.6919578
```

## Significance (default)

The default is a one-sided test at `alpha = 0.025` against
`null_value = 0`. This equals one side of a two-sided test at 5%, as
recommended in ICH E9. Significance in the harmful direction is not a
success.

If you really need the probability of significance in either direction,
sum both directions:

``` r

pos::normal_diff(effect = 0.4, effect_sd = 0.2, resid_sd = 1, n1 = 100, direction = "greater") +
  pos::normal_diff(effect = 0.4, effect_sd = 0.2, resid_sd = 1, n1 = 100, direction = "less")
#> [1] 0.6948076
```

## Relevance criterion (dual criterion)

A significant result can still be too small to matter. `crit_value`
additionally requires the observed effect to exceed a clinically (or
commercially) relevant value [(Roychoudhury et al.,
2018)](https://doi.org/10.1177/1740774518770661):

``` r

pos::normal_diff(effect = 0.4, effect_sd = 0.2, resid_sd = 1, n1 = 100, direction = "greater", crit_value = 0.4, plot = TRUE)
#> [1] 0.5
```

![](success_files/figure-html/unnamed-chunk-4-1.png)

The dashed black line is the success threshold. Here it is `crit_value`,
since it is stricter than significance (the blue `crit_alpha` line).

Requiring an observed effect as large as the expected effect gives a PoS
of at most 50%.

## Relevance criterion only

Set `alpha = 1` to drop the significance requirement. This is useful for
go/no-go criteria in early-phase studies, e.g. “go if the observed
effect exceeds 0.3”:

``` r

pos::normal_diff(effect = 0.4, effect_sd = 0.2, resid_sd = 1, n1 = 50, direction = "greater", alpha = 1, crit_value = 0.3)
#> [1] 0.6381632
```

## Non-inferiority

Set `null_value` to the non-inferiority margin. Here, the new treatment
must be no more than 0.2 worse than the reference:

``` r

pos::normal_diff(effect = 0, effect_sd = 0.1, resid_sd = 1, n1 = 300, direction = "greater", null_value = -0.2, plot = TRUE)
#> [1] 0.6215687
```

![](success_files/figure-html/unnamed-chunk-6-1.png)

For ratio measures, the margin is on the log scale,
e.g. `null_value = log(1.25)` for a rate ratio with
`direction = "less"`.

## Direction

`direction` sets which side of the success threshold is success. It has
no default, because whether higher or lower is better depends on the
endpoint, e.g. lower for HbA1c and higher for a response rate. `effect`,
`null_value`, and `crit_value` keep their sign regardless of
`direction`:

``` r

# Lower is better: expected decrease of 0.4
pos::normal_diff(effect = -0.4, effect_sd = 0.2, resid_sd = 1, n1 = 100, direction = "less")
#> [1] 0.6919578

# Higher is better on a count endpoint: expected increase of 30%
pos::negbin_rr(effect = log(1.3), effect_sd = 0.1, mean2 = 2, dispersion = 0.5, n1 = 100, direction = "greater")
#> [1] 0.4842614
```

## Failure as success

`invert = TRUE` returns the probability of *not* succeeding:

``` r

pos::normal_diff(effect = 0.4, effect_sd = 0.2, resid_sd = 1, n1 = 100, direction = "greater", invert = TRUE)
#> [1] 0.3080422
```

This is mostly useful in
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md),
to get the probability of a specific outcome pattern, e.g. that one
trial succeeds and the other fails. See [Joint
PoS](https://novonordisk-opensource.github.io/pos/articles/joint.md).
