# Plotting

## Built-in plot

Set `plot = TRUE` to show the prior predictive distribution of the
estimate, i.e., the distribution of estimates across many hypothetical
trials. It is shaded by success and failure:

``` r

pos::normal_diff(effect = 0.3, effect_sd = 0.15, resid_sd = 1, n1 = 300, direction = "greater", crit_value = 0.25, plot = TRUE)
#> [1] 0.615151
```

![](plotting_files/figure-html/unnamed-chunk-2-1.png)

The vertical lines are:

- `null_value`: the null value (or non-inferiority margin).
- `crit_alpha`: the significance criterion, i.e., the estimate at which
  the result becomes significant.
- `crit_value`: the relevance criterion (only if set).

The dashed black line is the success threshold, i.e., the strictest of
`crit_alpha` and `crit_value`. The criteria (`crit_alpha` and
`crit_value`) are also dashed, while `null_value` is dotted because it
is only a reference. The green area is the Probability of Success (PoS).
Ratio measures are shown on their display scale (e.g. odds ratio), not
the Wald scale (e.g. log odds ratio).

## Built-in plot for `*_sim()` functions

`*_sim()` functions plot too. The density is a mixture over the draws,
so it can be non-normal:

``` r

library(distributional)
pos::negbin_rr_sim(
  effect = RBesT::mixnorm(inf = c(0.7, log(0.7), 0.1), rob = c(0.3, 0, 0.4), sigma = 1),
  mean2 = 1.2, dispersion = 0.5, n1 = 200,
  direction = "less",
  plot = TRUE
)
#> [1] 0.6242785
```

![](plotting_files/figure-html/unnamed-chunk-3-1.png)

The success threshold often varies across draws. Here, the residual SD
is uncertain, so the standard error, and thereby `crit_alpha`, differs
between draws:

``` r

pos::normal_diff_sim(
  effect = dist_normal(0.3, 0.15),
  resid_sd = dist_lognormal(0, 0.2),  # Uncertain residual SD
  n1 = 150,
  direction = "greater",
  crit_value = 0.2,
  plot = TRUE
)
#> [1] 0.632134
```

![](plotting_files/figure-html/unnamed-chunk-4-1.png)

No single estimate separates success from failure then. An estimate of,
say, 0.25 is significant in draws with a small residual SD but not in
draws with a large one. The plot shows this directly:

- **Shading:** for each draw, the estimates beyond *that draw’s* success
  threshold count as success. Success (green) is stacked below failure
  (red), so where they overlap, the green height is the share of
  estimates at that value which lead to success. The green area is still
  the PoS.
- **Success boundary:** the edge of the green area. It is vertical where
  a fixed criterion binds (here `crit_value = 0.2`) and curved where a
  varying criterion binds (here `crit_alpha`). There is no single dashed
  line as in the closed-form plot.
- **Reference lines:** a reference line that is fixed across draws is
  vertical, as in the closed-form plot. A reference line that varies is
  drawn as the success boundary it *alone* would give, so it follows the
  edge of the green area where it binds and separates from it where it
  does not. Here, the dashed `crit_alpha` curve continues below
  `crit_value`: those estimates would have been significant, but fail
  the relevance criterion. Its label sits where the curve splits the
  density in half.

When the success threshold is the same in all draws (e.g., only the
effect is uncertain), the plot is identical to the closed-form plot.

## Customizing

Pass a list instead of `TRUE` to change titles, limits, line labels, and
region labels. Use `NULL` to remove lines or labels:

``` r

pos::normal_diff(
  effect = 0.3, effect_sd = 0.15, resid_sd = 1, n1 = 300, direction = "greater", crit_value = 0.25,
  plot = list(
    # {pos}-specific arguments
    lines = c(crit_value = "MCID", crit_alpha = "p < 0.025"),  # Drops null_value
    regions = c(success = "go", failure = "no-go"),

    # Everything else is passed directly to plot()
    main = "Phase 3 design",
    xlab = "Difference in symptom score",
    xlim = c(-0.2, 0.8)
  )
)
#> [1] 0.615151
```

![](plotting_files/figure-html/unnamed-chunk-5-1.png)

The plot uses base graphics, so you can combine plots with
`par(mfrow = ...)` and add to them with
e.g. [`abline()`](https://rdrr.io/r/graphics/abline.html).

## PoS curves in base R

All closed-form functions are vectorized, so curves are one-liners:

``` r

# Vectorized calculation of pos
n1 = 20:400
the_pos = pos::normal_diff(effect = 0.3, effect_sd = 0.15, resid_sd = 1, n1 = n1, direction = "greater")
the_power = pos::normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 1, n1 = n1, direction = "greater")

# Plot
plot(n1, the_pos, type = "l", ylim = c(0, 1), xlab = "Participants per arm", ylab = "PoS")
lines(n1, the_power, lty = 2)
legend("bottomright", c("PoS", "Classical power"), lty = 1:2)
```

![](plotting_files/figure-html/unnamed-chunk-6-1.png)

Note how PoS flattens out while classical power approaches 100%, because
power ignores the proportion of the prior (true effect) that is in the
non-success region.

## `ggplot2`: scenarios

Use [`expand.grid()`](https://rdrr.io/r/base/expand.grid.html) to build
a grid of scenarios and compute PoS in one vectorized call:

``` r

library(ggplot2)

# Calculate pos over scenarios
df = expand.grid(
  n1 = seq(50, 600, by = 5),
  effect = c(0.2, 0.3, 0.4),
  effect_sd = c(0, 0.15)
)
df$pos = pos::normal_diff(effect = df$effect, effect_sd = df$effect_sd, resid_sd = 1, n1 = df$n1, direction = "greater")

# Plot
ggplot(df, aes(x = n1, y = pos, color = factor(effect), linetype = factor(effect_sd))) +
  geom_line(linewidth = 1) +
  facet_wrap(~factor(effect)) +
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.1)) +
  labs(x = "Participants per arm", y = "PoS", color = "effect", linetype = "effect_sd")
```

![](plotting_files/figure-html/unnamed-chunk-7-1.png)

A heatmap is useful for two continuous inputs. Here, PoS as a function
of the expected effect and the uncertainty about it, with contours at
50%, 70%, 80%, and 90%:

``` r

# Calculate pos over scenarios
df = expand.grid(effect = seq(0, 0.5, by = 0.01), effect_sd = seq(0, 0.3, by = 0.01))
df$pos = pos::normal_diff(effect = df$effect, effect_sd = df$effect_sd, resid_sd = 1, n1 = 200, direction = "greater")

# Plot
ggplot(df, aes(x = effect, y = effect_sd)) +
  geom_raster(aes(fill = pos)) +
  geom_contour(aes(z = pos), breaks = c(0.5, 0.7, 0.8, 0.9), color = "white") +
  scale_fill_viridis_c(labels = scales::percent, limits = c(0, 1))
```

![](plotting_files/figure-html/unnamed-chunk-8-1.png)

## `ggplot2`: simulation draws

`output = "draws"` returns a data frame, ready for `ggplot2`. Here is
the predictive distribution of the estimate (`estimate`), colored by
success. With an uncertain residual SD (`resid_sd`), the success
threshold varies across draws, so success and failure overlap.

This is effectively what `plot = TRUE` draws: compare with the [built-in
plot for `*_sim()` functions](#built-in-plot-sim) above, which uses the
same inputs. The built-in plot integrates over the sampling error of
each draw in closed form instead of sampling `estimate`, so it is
smooth, without binning or Monte Carlo noise.

``` r

# Simulate with an uncertain true effect and residual SD
draws = pos::normal_diff_sim(
  effect = dist_normal(0.3, 0.15),
  resid_sd = dist_lognormal(0, 0.2),
  n1 = 150,
  direction = "greater",
  crit_value = 0.2,
  output = "draws",
  ndraws = 1e6
)

# Plot histogram.
ggplot(draws, aes(x = estimate, fill = success)) +
  geom_histogram(bins = 100) +
  scale_fill_manual(values = c("#FFB9AC", "#8CE88C")) +  # Like the built-in plot: 45% tomato/green3 on white
  labs(x = "Estimated mean difference")
```

![](plotting_files/figure-html/unnamed-chunk-9-1.png)

And power for each draw, given its true effect and residual SD, to see
what drives the PoS.

``` r

ggplot(draws[1:5000, ], aes(x = effect, y = power, color = resid_sd)) +
  geom_point(size = 0.6) +
  scale_color_viridis_c() +
  labs(x = "True effect", y = "Power")
```

![](plotting_files/figure-html/unnamed-chunk-10-1.png)
