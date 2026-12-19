# Utility

Sample sizes are usually chosen to reach a conventional target such as
80% Probability of Success (PoS) (see [Sample
size](https://novonordisk-opensource.github.io/pos/articles/sample-size.md)).
If you can put numbers on costs and gains, you can instead choose the
sample size that maximizes the expected value. Here with a gain of 100
(arbitrary units) if successful and a cost of 0.05 per participant:

``` r

# Scan sample sizes
n1 = 10:1000
pos_n1 = pos::normal_diff(effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = n1, direction = "greater")

# Compute utility
value = 100 * pos_n1 - 0.05 * 2 * n1
maximum = n1[which.max(value)]

# Plot
plot(n1, value, type = "l", xlab = "Participants per arm", ylab = "Expected value")
abline(v = maximum, lty = 2)
```

![](utility_files/figure-html/unnamed-chunk-2-1.png)
