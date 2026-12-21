# Sample size

Each `<family>_<measure>()` function has an `*_n()` variant that finds
the sample size for a target Probability of Success (PoS)
[(Chuang-Stein, 2006)](https://doi.org/10.1002/pst.232). It returns
`n1`, the sample size in group 1 (or `events1` for
[`surv_hr_n()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)).

``` r

pos::normal_diff_n(effect = 0.3, effect_sd = 0.1, resid_sd = 1, pos = 0.8, direction = "greater")
#> [1] 225.8621
```

## Allocation

`n2` defaults to `n1`. Pass a function of `n1` to hold an allocation
ratio during the search, or a constant to fix group 2:

``` r

# 2:1 allocation
pos::normal_diff_n(effect = 0.3, effect_sd = 0.1, resid_sd = 1, pos = 0.8, n2 = \(n1) n1 / 2, direction = "greater")
#> [1] 338.7932

# One-sample
pos::normal_diff_n(effect = 0.3, effect_sd = 0.1, resid_sd = 1, pos = 0.8, n2 = Inf, direction = "greater")
#> [1] 112.9311
```

## Classical power vs. PoS

Sizing for 80% classical power assumes that the true effect is known. If
it isn’t, the actual PoS of that design is lower. Sizing for 80% PoS
requires more participants:

``` r

n_power = pos::normal_diff_n(effect = 0.3, effect_sd = 0, resid_sd = 1, pos = 0.8, direction = "greater")
n_pos = pos::normal_diff_n(effect = 0.3, effect_sd = 0.1, resid_sd = 1, pos = 0.8, direction = "greater")
c(n_power = n_power, n_pos = n_pos)
#>  n_power    n_pos 
#> 174.4195 225.8621

# PoS of the design sized for power
pos::normal_diff(effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = n_power, direction = "greater")
#> [1] 0.7307588
```

## The PoS ceiling

With uncertainty about the effect, there is always some probability that
the true effect is null or harmful. No sample size can overcome that, so
PoS has a ceiling. For significance-only success, it is the prior
probability that the true effect is on the success side of `null_value`,
i.e., the probability of benefit in a superiority test:

``` r

pnorm(0.3 / 0.3)  # P(true effect > 0) with effect = 0.3, effect_sd = 0.3
#> [1] 0.8413447
pos::normal_diff(effect = 0.3, effect_sd = 0.3, resid_sd = 1, n1 = c(100, 1000, 10000, 1e6), direction = "greater")
#> [1] 0.5274266 0.7580644 0.8176907 0.8390961
```

Classical power approaches 1 as the sample size grows, while PoS levels
off below the ceiling:

Show code

``` r

n1 = 10^seq(1, 5, length.out = 200)
plot(n1, pos::normal_diff(effect = 0.3, effect_sd = 0.3, resid_sd = 1, n1 = n1, direction = "greater"),
     type = "l", log = "x", xaxt = "n", ylim = c(0, 1),
     xlab = "Participants per arm (log scale)", ylab = "PoS")
axis(1, at = 10^(1:5), labels = format(10^(1:5), big.mark = ",", scientific = FALSE, trim = TRUE))
lines(n1, pos::normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 1, n1 = n1, direction = "greater"), lty = 2)
abline(h = pnorm(0.3 / 0.3), lty = 3, col = "grey40")
legend("bottomright", c("Classical power (effect_sd = 0)", "PoS (effect_sd = 0.3)", "PoS ceiling"),
       lty = c(2, 1, 3), col = c("black", "black", "grey40"))
```

![](sample-size_files/figure-html/unnamed-chunk-6-1.png)

`_n()` throws an informative error if the target exceeds what is
achievable:

``` r

pos::normal_diff_n(effect = 0.3, effect_sd = 0.3, resid_sd = 1, pos = 0.9, direction = "greater")
#> Error:
#> ! `pos` exceeds the maximum achievable PoS (0.839).
```

The ceiling is even lower with `crit_value`, since PoS then approaches
`P(true effect > crit_value)`. If `effect < crit_value`, PoS can peak
above this limit and then fall.

## Sensitivity

Sample size calculations are only as good as their assumptions. A table
across plausible scenarios is a good habit:

``` r

scenarios = expand.grid(effect = c(0.2, 0.3, 0.4), effect_sd = c(0, 0.05, 0.1))
scenarios$n1 = mapply(
  \(effect, effect_sd) pos::normal_diff_n(effect = effect, effect_sd = effect_sd, resid_sd = 1, pos = 0.8, direction = "greater"),
  scenarios$effect, scenarios$effect_sd
)
scenarios$n1 = ceiling(scenarios$n1)
scenarios
#>   effect effect_sd  n1
#> 1    0.2      0.00 393
#> 2    0.3      0.00 175
#> 3    0.4      0.00  99
#> 4    0.2      0.05 455
#> 5    0.3      0.05 187
#> 6    0.4      0.05 102
#> 7    0.2      0.10 703
#> 8    0.3      0.10 226
#> 9    0.4      0.10 114
```

See
[Plotting](https://novonordisk-opensource.github.io/pos/articles/plotting.md)
for PoS curves across sample sizes.

## Simulation-based sample size

There is no `*_n()` for the `*_sim()` functions. Instead, compute PoS
over a grid of sample sizes and pick the smallest one that reaches the
target. Resetting the seed for every `n1` (common random numbers) makes
the curve smooth:

``` r

library(distributional)
pos_sim = function(n1) {
  set.seed(1)
  pos::binom_or_sim(effect = dist_normal(log(1.8), 0.2), prob2 = dist_beta(30, 70), n1 = n1, direction = "greater", ndraws = 2e4)
}
n1 = seq(100, 400, by = 10)
pos_n1 = sapply(n1, pos_sim)
min(n1[pos_n1 >= 0.8])
#> [1] 280
```

The 80% target is a convention. See
[Utility](https://novonordisk-opensource.github.io/pos/articles/utility.md)
to choose the sample size that maximizes expected value instead.

## Sample sizes for two studies

There is no `_n()` for
[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
either, and with several studies there are several sample sizes to
choose. Scan a grid instead. Below, study B is run in a population with
a smaller expected effect and a more variable outcome. The true effects
are correlated (`cor_study = 0.7`) but not identical:

``` r

joint_pos = function(n_a, n_b) {
  studies = list(
    study_a = list(primary = list(fn = pos::normal_diff, effect = 0.35, effect_sd = 0.1, resid_sd = 1,   n1 = n_a, direction = "greater")),
    study_b = list(primary = list(fn = pos::normal_diff, effect = 0.3,  effect_sd = 0.1, resid_sd = 1.5, n1 = n_b, direction = "greater"))
  )
  pos::joint(studies, cor_study = 0.7)
}
n_a = seq(50, 800, by = 10)
n_b = seq(50, 800, by = 10)
pos_grid = outer(n_a, n_b, Vectorize(joint_pos))

# Smallest total sample size that reaches 80% joint PoS
grid = expand.grid(n_a = n_a, n_b = n_b)
grid$pos = as.vector(pos_grid)
reached = grid[grid$pos >= 0.8, ]
best = reached[which.min(reached$n_a + reached$n_b), ]
best
#>      n_a n_b       pos
#> 4133 330 590 0.8005327
```

A heatmap with contours shows the trade-off between the two studies. The
dashed lines mark the smallest total sample size that reaches 80% joint
PoS:

``` r

par(mar = c(4, 4, 1, 1))
image(n_a, n_b, pos_grid, col = hcl.colors(50, "viridis"), zlim = c(0, 1), asp = 1,
      xlab = "Participants per arm, study A", ylab = "Participants per arm, study B")
contour(n_a, n_b, pos_grid, levels = seq(0.1, 0.9, by = 0.1), add = TRUE, col = "white")
abline(v = best$n_a, h = best$n_b, lty = 2)
```

![](sample-size_files/figure-html/unnamed-chunk-11-1.png)

The contours flatten out to the right: once study A is large, adding
participants to it barely raises the joint PoS, because study B is the
bottleneck. The cheapest way to reach 80% gives study B more
participants than study A.
